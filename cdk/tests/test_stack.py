"""The templates that ``cdk deploy`` would send to AWS."""

import ast
import json
from pathlib import Path

import aws_cdk as cdk
import pytest
from aws_cdk.assertions import Match, Template

from github import GitHubStack
from settings import ENVIRONMENTS, Settings
from settings import load_settings as load_settings_file
from stack import CONTROLLER, PROFILES, CodFreqStack

WORKFLOW = CONTROLLER.parent / '.github' / 'workflows' / 'deploy.yml'
NAMES = sorted(path.stem for path in ENVIRONMENTS.glob('*.toml'))


def load_settings(name: str, **overrides: str) -> Settings:
    """Load an environment, by default with the tag that the workflow would give"""
    return load_settings_file(name, {'image_tag': 'abc', **overrides}.get)


@pytest.fixture(scope='module', params=NAMES)
def template(request: pytest.FixtureRequest) -> Template:
    settings = load_settings(request.param)
    return Template.from_stack(CodFreqStack(cdk.App(), 'Stack', settings))


def get_environment(template: Template) -> dict[str, object]:
    functions = template.find_resources('AWS::Lambda::Function', {'Properties': {'Handler': 'main.dispatch'}})
    (function,) = functions.values()
    environment: dict[str, object] = function['Properties']['Environment']['Variables']
    return environment


def test_nothing_shared_is_created(template: Template) -> None:
    """Deleting the stack must not touch data or the network"""
    services = {one['Type'].split('::')[1] for one in template.to_json()['Resources'].values()}
    # These upload the profiles and change the domain
    assert services - {'CDKBucketDeployment', 'AWS'} == {'ApiGateway', 'ECS', 'IAM', 'Lambda', 'Logs'}
    template.resource_count_is('AWS::ECS::Cluster', 0)


def test_controller_gets_its_settings(template: Template) -> None:
    """Every variable that main.py reads is set, and no other"""
    tree = ast.parse((CONTROLLER / 'main.py').read_text())
    names = {
        node.args[0].value
        for node in ast.walk(tree)
        if isinstance(node, ast.Call) and ast.unparse(node.func) == 'os.environ.get'
        if isinstance(node.args[0], ast.Constant)
    }
    assert names and names == get_environment(template).keys()


def test_controller_finds_the_runner(template: Template) -> None:
    environment = get_environment(template)
    ((task_id, task),) = template.find_resources('AWS::ECS::TaskDefinition').items()
    (container,) = task['Properties']['ContainerDefinitions']
    assert environment['ECS_TASK_DEFINITION'] == {'Ref': task_id}
    assert environment['ECS_CONTAINER'] == container['Name']
    options = container['LogConfiguration']['Options']
    assert environment['ECS_LOG_GROUP'] == options['awslogs-group']
    assert options['awslogs-stream-prefix'] == 'ecs'
    assert {'Name': 'CODFREQ_BUCKET', 'Value': environment['S3_BUCKET']} in container['Environment']


def test_permissions(template: Template) -> None:
    statements = [
        statement
        for name, policy in template.find_resources('AWS::IAM::Policy').items()
        for statement in policy['Properties']['PolicyDocument']['Statement']
        if not name.startswith('ProfilesRole')
    ]
    actions: set[str] = set()
    for statement in statements:
        names = statement['Action']
        names = [names] if isinstance(names, str) else names
        actions.update(names)
        # These have no resource to name
        if names != ['ecr:GetAuthorizationToken'] and 'xray:PutTraceSegments' not in names:
            assert statement['Resource'] != '*', statement
    assert not [one for one in actions if '*' in one or 'Delete' in one]
    needed = {'ecs:RunTask', 'ecs:DescribeTasks', 'iam:PassRole', 'logs:GetLogEvents'}
    assert needed | {'s3:ListBucket', 's3:GetObject', 's3:PutObject'} <= actions


def test_domain_points_to_the_api() -> None:
    """Only the target of the mapping changes, and nothing happens when the stack is deleted"""
    template = Template.from_stack(CodFreqStack(cdk.App(), 'Stack', load_settings('prod')))
    ((_, resource),) = template.find_resources('Custom::AWS').items()
    ((api, _),) = template.find_resources('AWS::ApiGateway::RestApi').items()
    ((stage, _),) = template.find_resources('AWS::ApiGateway::Stage').items()
    properties = resource['Properties']
    assert 'Delete' not in properties and properties['Create'] == properties['Update']
    # The reference to the stage also makes sure that it exists before
    text = ''.join(
        one if isinstance(one, str) else f"<{one['Ref']}>" for one in properties['Create']['Fn::Join'][1]
    )
    call = json.loads(text)
    assert (call['service'], call['action']) == ('APIGateway', 'updateBasePathMapping')
    assert call['parameters'] == {
        'domainName': 'codfreq-api.hivdb.org',
        'basePath': '(none)',
        'patchOperations': [
            {'op': 'replace', 'path': '/restapiId', 'value': f'<{api}>'},
            {'op': 'replace', 'path': '/stage', 'value': f'<{stage}>'},
        ],
    }


def test_domain_is_optional() -> None:
    settings = load_settings('prod', domain='')
    template = Template.from_stack(CodFreqStack(cdk.App(), 'Stack', settings))
    template.resource_count_is('Custom::AWS', 0)


def test_browser_can_read_errors(template: Template) -> None:
    template.has_resource_properties('AWS::ApiGateway::Method', {'HttpMethod': 'OPTIONS'})
    template.resource_properties_count_is(
        'AWS::ApiGateway::GatewayResponse',
        {'ResponseParameters': Match.object_like({'gatewayresponse.header.Access-Control-Allow-Origin': "'*'"})},
        2,
    )


def test_production_is_protected() -> None:
    stack = CodFreqStack(cdk.App(), 'Stack', load_settings('prod'))
    assert stack.termination_protection
    Template.from_stack(stack).all_resources('AWS::Logs::LogGroup', {'DeletionPolicy': 'Retain'})


def test_profiles_are_uploaded_before_the_rest() -> None:
    kind = 'Custom::CDKBucketDeployment'
    template = Template.from_stack(CodFreqStack(cdk.App(), 'Stack', load_settings('prod')))
    template.resource_count_is(kind, 1)
    template.has_resource_properties(
        kind,
        {
            'DestinationBucketName': get_environment(template)['S3_BUCKET'],
            'DestinationBucketKeyPrefix': 'profiles',
            'Prune': True,
            # Files stay if the stack is deleted
            'RetainOnDelete': Match.absent(),
        },
    )
    (upload,) = template.find_resources(kind)
    for resource in ('AWS::ECS::TaskDefinition', 'AWS::Lambda::Function'):
        template.has_resource(resource, {'DependsOn': Match.array_with([upload])})


def test_profiles_are_not_uploaded_without_the_setting() -> None:
    """Another environment can share the bucket of production"""
    settings = load_settings('prod', upload_profiles='false')
    template = Template.from_stack(CodFreqStack(cdk.App(), 'Stack', settings))
    template.resource_count_is('Custom::CDKBucketDeployment', 0)


def test_upload_can_change_only_profiles() -> None:
    """The bucket also has the files of the users"""
    app = cdk.App()
    template = Template.from_stack(CodFreqStack(app, 'Stack', load_settings('prod')))
    policies = template.find_resources('AWS::IAM::Policy')
    (policy,) = [one for name, one in policies.items() if name.startswith('ProfilesRole')]
    for statement in policy['Properties']['PolicyDocument']['Statement']:
        actions = statement['Action']
        actions = [actions] if isinstance(actions, str) else actions
        if 's3:PutObject' in actions or 's3:DeleteObject' in actions:
            assert json.dumps(statement['Resource']).endswith('/profiles/*"]]}')
        else:
            assert {one for one in actions if one.startswith('s3:')} <= {'s3:GetObject', 's3:ListBucket'}
    (upload,) = template.find_resources('Custom::CDKBucketDeployment').values()
    (source,) = upload['Properties']['SourceBucketNames']
    assert f':s3:::{source}/*' in json.dumps(policy)


def test_profiles_are_complete(tmp_path: Path) -> None:
    """The uploaded files are those of the folder, because others are deleted from the bucket"""
    app = cdk.App(outdir=str(tmp_path))
    CodFreqStack(app, 'Stack', load_settings('prod'))
    app.synth()
    uploaded = {
        path.name: path.read_bytes()
        for path in tmp_path.glob('asset.*/*.json')
        if (path.parent / 'HIV1.json').exists()
    }
    assert uploaded == {path.name: path.read_bytes() for path in PROFILES.iterdir()}


def test_overrides() -> None:
    values = {'image_tag': 'v2', 'runner_cpu': '8192', 'subnets': 'a,b', 'protect': 'false'}
    settings = load_settings('prod', **values)
    assert (settings.image_tag, settings.runner_cpu) == ('v2', 8192)
    assert (settings.subnets, settings.protect) == (['a', 'b'], False)
    template = Template.from_stack(CodFreqStack(cdk.App(), 'Stack', settings))
    assert '/codfreq-runner:v2' in json.dumps(template.to_json())


@pytest.mark.parametrize(
    'key, value', [('runner_disk', '20'), ('runner_cpu', 'many'), ('protect', 'yes'), ('image_tag', '')]
)
def test_invalid_overrides(key: str, value: str) -> None:
    with pytest.raises(ValueError):
        load_settings('prod', **{key: value})


def test_invalid_files(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    with pytest.raises(ValueError, match='use one of prod'):
        load_settings('production')
    text = (ENVIRONMENTS / 'prod.toml').read_text()
    (tmp_path / 'a.toml').write_text(text + 'colour = "red"\n')
    (tmp_path / 'b.toml').write_text(text)
    monkeypatch.setattr('settings.ENVIRONMENTS', tmp_path)
    with pytest.raises(ValueError, match='colour'):
        load_settings('a')
    with pytest.raises(ValueError, match='image_tag'):
        load_settings_file('b')


def test_runner_is_arm64(template: Template) -> None:
    """The workflow builds the image only for this architecture"""
    template.has_resource_properties('AWS::ECS::TaskDefinition', {'RuntimePlatform': {'CpuArchitecture': 'ARM64'}})
    assert 'PLATFORM=linux/arm64' in WORKFLOW.read_text()


@pytest.mark.parametrize('create_provider', [True, False])
def test_github_roles(create_provider: bool) -> None:
    """A role trusts only jobs of its own environment in this repository"""
    stack = GitHubStack(cdk.App(), 'Stack', load_settings('prod'), NAMES, create_provider)
    template = Template.from_stack(stack)
    template.resource_count_is('AWS::IAM::OIDCProvider', int(create_provider))
    roles = {one['Properties']['RoleName']: one for one in template.find_resources('AWS::IAM::Role').values()}
    assert roles.keys() == {f'CodFreqDeploy-{name}' for name in NAMES}
    for name in NAMES:
        (statement,) = roles[f'CodFreqDeploy-{name}']['Properties']['AssumeRolePolicyDocument']['Statement']
        assert statement['Action'] == 'sts:AssumeRoleWithWebIdentity'
        (condition,) = statement['Condition'].items()
        assert condition[0] == 'StringEquals'
        subjects = condition[1]['token.actions.githubusercontent.com:sub']
        assert all(one.startswith('repo:hivdb') and one.endswith(f':environment:{name}') for one in subjects)
        assert condition[1]['token.actions.githubusercontent.com:aud'] == 'sts.amazonaws.com'
        assert f'role/CodFreqDeploy-{name}\n' in WORKFLOW.read_text()
