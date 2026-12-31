"""The Lambda function that starts the runner and answers the website."""

import importlib.util
import io
import json
import sys
from datetime import datetime, timedelta, timezone
from pathlib import Path
from types import ModuleType, SimpleNamespace

import pytest

CONTROLLER = Path(__file__).parents[1] / 'lambda-controller' / 'main.py'
Answer = tuple[int, dict]


class ClientError(Exception):
    pass


class NoSuchKey(ClientError):
    pass


class ResourceNotFoundException(ClientError):
    pass


class S3:
    exceptions = SimpleNamespace(NoSuchKey=NoSuchKey)

    def __init__(self) -> None:
        self.objects: dict[str, bytes] = {}

    def put_object(self, Key: str, Body: bytes, **_: str) -> None:
        self.objects[Key] = Body

    def get_object(self, Key: str, **_: str) -> dict:
        if Key not in self.objects:
            raise NoSuchKey
        return {'Body': io.BytesIO(self.objects[Key])}

    def head_object(self, Key: str, **_: str) -> None:
        self.get_object(Key)

    def list_objects_v2(self, Prefix: str, **_: str | int) -> dict:
        contents = [{'Key': key} for key in self.objects if key.startswith(Prefix)]
        return {'Contents': contents, 'IsTruncated': False}

    def generate_presigned_post(self, Key: str, **_: str) -> dict:
        return {'url': Key}

    def generate_presigned_url(self, _: str, Params: dict, **__: str) -> str:
        return str(Params['Key'])


class ECS:
    """Every started task runs until the test changes ``state``"""

    def __init__(self) -> None:
        self.commands: list[list[str]] = []
        self.state: dict = {'lastStatus': 'RUNNING'}
        self.failures: list[dict] = []
        self.is_allowed = True
        self.asked: list[str] = []

    def run_task(self, overrides: dict, **options: dict) -> dict:
        self.options = options
        self.commands.append(overrides['containerOverrides'][0]['command'])
        return {'tasks': [{'taskArn': f'arn:aws:ecs:us-west-2:1:task/cluster/{len(self.commands)}'}]}

    def describe_tasks(self, tasks: list[str], **_: str) -> dict:
        if not self.is_allowed:
            raise ClientError('AccessDenied')
        self.asked = tasks
        return {'tasks': [] if self.failures else [self.state for _ in tasks], 'failures': self.failures}


class Logs:
    exceptions = SimpleNamespace(ResourceNotFoundException=ResourceNotFoundException)

    def __init__(self) -> None:
        self.streams: dict[str, list[dict]] = {}

    def write(self, task: int, *messages: str | dict) -> None:
        stream = self.streams.setdefault(f'ecs/codfreq-runner/{task}', [])
        for one in messages:
            stream.append({'message': one if isinstance(one, str) else json.dumps(one), 'timestamp': len(stream) + 1})

    def get_log_events(self, logGroupName: str, logStreamName: str, startTime: int, **_: str | int) -> dict:
        self.group = logGroupName
        if logStreamName not in self.streams:
            raise ResourceNotFoundException
        events = [one for one in self.streams[logStreamName] if one['timestamp'] >= startTime]
        return {'events': events, 'nextForwardToken': ''}


class Site:
    """Does what the website does"""

    def __init__(self, monkeypatch: pytest.MonkeyPatch) -> None:
        self.s3, self.ecs, self.logs = S3(), ECS(), Logs()
        clients = {'s3': self.s3, 'ecs': self.ecs, 'logs': self.logs}
        modules = {
            'boto3': {'client': lambda name, **_: clients[name]},
            'botocore': {},
            'botocore.client': {'Config': dict},
            'botocore.exceptions': {'ClientError': ClientError},
        }
        for name, content in modules.items():
            module = ModuleType(name)
            module.__dict__.update(content)
            monkeypatch.setitem(sys.modules, name, module)
        spec = importlib.util.spec_from_file_location('controller', CONTROLLER)
        assert spec and spec.loader
        self.main = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.main)
        self.s3.objects['profiles/HIV1.json'] = b'{}'
        self.key = ''

    def post(self, name: str, **request: object) -> Answer:
        body = json.dumps({'taskKey': self.key, **request})
        answer = self.main.dispatch({'pathParameters': {'handler': name}, 'body': body}, None)
        assert answer['headers']['Access-Control-Allow-Origin'] == '*'
        return answer['statusCode'], json.loads(answer.get('body') or json.dumps(answer['headers']))

    def start(self, runners: int = 1) -> 'Site':
        self.key = self.post('create-task', options={'fastpConfig': {}})[1]['taskKey']
        status, answer = self.post('direct-upload', fileNames=['a.fastq'])
        assert status == 200
        for one in answer['presignedPosts']:
            self.s3.objects[one['url']] = b''
        pairs = [{'name': 'a', 'pair': ['a.fastq', None], 'n': 1}]
        status, answer = self.post('trigger-runner', runners=[{'profile': 'HIV1.json'}] * runners, pairInfo=pairs)
        assert (status, answer['status']) == (200, 'await-runner')
        return self

    def poll(self) -> Answer:
        return self.post('fetch-runner-logs')


@pytest.fixture
def site(monkeypatch: pytest.MonkeyPatch) -> Site:
    return Site(monkeypatch)


def test_success(site: Site) -> None:
    site.start(runners=2)
    assert site.ecs.commands == [['bin/align-all-s3', '-r', 'HIV1.json', '-p', f'tasks/{site.key}/']] * 2
    # no log yet
    assert site.poll()[1]['status'] == 'await-runner'
    site.logs.write(1, 'no JSON', {'op': 'alignment'}, {'op': 'done'})
    status, answer = site.poll()
    assert (status, answer['status']) == (200, 'await-runner')
    assert [one['op'] for one in answer['taskEvents'][0]['events']] == ['alignment', 'done']
    assert site.post('fetch-codfreqs') == (400, {'error': 'this task is not finished yet'})
    site.logs.write(2, {'op': 'done'})
    assert site.poll()[1]['status'] == 'success'
    status, answer = site.post('fetch-codfreqs')
    assert (status, answer['location']) == (302, f'tasks/{site.key}/response.json')


def test_new_upload_links(site: Site) -> None:
    """A long upload needs new links, because they expire"""
    site.key = site.post('create-task', options={'fastpConfig': {}})[1]['taskKey']
    first = site.post('direct-upload', fileNames=['a.fastq', 'b.fastq'])[1]
    status, second = site.post('direct-upload', fileNames=['b.fastq'])
    assert (status, second['presignedPosts']) == (200, first['presignedPosts'][1:])
    # both files are still needed
    pairs = [{'name': name, 'pair': [f'{name}.fastq', None], 'n': 1} for name in 'ab']
    request = {'runners': [{'profile': 'HIV1.json'}], 'pairInfo': pairs}
    site.s3.objects[second['presignedPosts'][0]['url']] = b''
    status, answer = site.post('trigger-runner', **request)
    assert (status, answer['missingFiles']) == (400, ['a.fastq'])
    site.s3.objects[first['presignedPosts'][0]['url']] = b''
    assert site.post('trigger-runner', **request)[0] == 200
    # no more changes while the runner works
    assert site.post('direct-upload', fileNames=['a.fastq'])[0] == 404


def test_error_of_the_runner(site: Site) -> None:
    site.start(runners=2)
    site.logs.write(1, {'op': 'done'})
    site.logs.write(2, {'op': 'error', 'message': 'Damaged FASTQ file.'}, {'op': 'error', 'message': 'stopped'})
    failed = (400, {'error': 'Damaged FASTQ file.', 'taskKey': site.key, 'status': 'failed'})
    assert site.poll() == failed
    # also later, when the page is opened again
    for name in ('fetch-runner-logs', 'fetch-codfreqs', 'fetch-codfreqs-zip', 'fetch-allfiles'):
        assert site.post(name) == failed


def test_log_of_a_finished_task(site: Site) -> None:
    """The page of the results still shows the warnings after a reload"""
    warning = {'op': 'warning', 'message': 'adapter trimming was skipped'}
    site.start()
    site.logs.write(1, warning, {'op': 'done'})
    first = site.poll()[1]
    saved = site.s3.objects[f'tasks/{site.key}/taskmeta.json']
    status, second = site.poll()
    assert (status, second['status']) == (200, 'success')
    assert second['taskEvents'] == first['taskEvents']
    assert second['lastUpdatedAt'] == first['lastUpdatedAt']
    # also when the log is deleted
    site.logs.streams.clear()
    status, answer = site.poll()
    assert (status, answer['status'], answer['taskEvents'][0]['events']) == (200, 'success', [])
    assert site.s3.objects[f'tasks/{site.key}/taskmeta.json'] == saved


def stopped(minutes: int, exit_code: int | None = None, reason: str = '') -> dict:
    container = {} if exit_code is None else {'exitCode': exit_code}
    stopped_at = datetime.now(tz=timezone.utc) - timedelta(minutes=minutes)
    return {'stoppedAt': stopped_at, 'stoppedReason': reason, 'containers': [container]}


def test_runner_is_killed(site: Site) -> None:
    site.start()
    site.logs.write(1, {'op': 'alignment'})
    # the last lines of the log may still arrive
    site.ecs.state = stopped(1, 137, 'OutOfMemory')
    assert site.poll()[0] == 200
    site.ecs.state = stopped(3, 137, 'OutOfMemory')
    status, answer = site.poll()
    assert (status, answer['status']) == (400, 'failed')
    assert answer['error'] == 'The CodFreq runner stopped unexpectedly (OutOfMemory).'
    # not saved: if the log was only late, the task succeeds
    site.logs.write(1, {'op': 'done'})
    assert site.poll()[1]['status'] == 'success'


def test_runner_does_not_start(site: Site) -> None:
    site.start()
    site.ecs.state = stopped(3, None, 'CannotPullContainerError')
    assert 'CannotPullContainerError' in site.poll()[1]['error']


def test_runner_is_forgotten(site: Site) -> None:
    site.start(runners=2)
    site.logs.write(1, {'op': 'done'})
    site.ecs.failures = [{'reason': 'MISSING'}]
    assert 'stopped unexpectedly' in site.poll()[1]['error']
    assert site.ecs.asked == ['2']


def test_runner_is_not_dead(site: Site) -> None:
    """Without permission, or if the runner ended normally, keep waiting"""
    site.start()
    site.ecs.state = stopped(3, 0)
    assert site.poll()[0] == 200
    site.ecs.state = stopped(3, 1)
    site.ecs.is_allowed = False
    assert site.poll()[0] == 200


def test_settings(monkeypatch: pytest.MonkeyPatch) -> None:
    """The function that was made without CDK has no settings and must work as before"""
    site = Site(monkeypatch).start()
    site.poll()
    network = site.ecs.options['networkConfiguration']['awsvpcConfiguration']
    assert (site.ecs.options['cluster'], site.logs.group) == ('codfreq-runner', '/ecs/codfreq-runner')
    assert (len(network['subnets']), len(network['securityGroups'])) == (2, 1)
    settings = {'ECS_CLUSTER': 'other', 'ECS_TASK_DEFINITION': 'arn:task:7', 'ECS_LOG_GROUP': '/ecs/new'}
    settings.update({'ECS_SUBNETS': 'a,b,c', 'ECS_SECURITY_GROUPS': 'd', 'ECS_CONTAINER': 'one'})
    for name, value in settings.items():
        monkeypatch.setenv(name, value)
    site = Site(monkeypatch).start()
    site.poll()
    options = site.ecs.options
    assert (options['cluster'], options['taskDefinition'], site.logs.group) == ('other', 'arn:task:7', '/ecs/new')
    network = options['networkConfiguration']['awsvpcConfiguration']
    assert (network['subnets'], network['securityGroups']) == (['a', 'b', 'c'], ['d'])


def test_task_saved_at_a_full_second(site: Site, monkeypatch: pytest.MonkeyPatch) -> None:
    now = datetime.now(tz=timezone.utc).replace(microsecond=0)
    monkeypatch.setattr(site.main, 'utcnow_text', now.isoformat)
    assert site.start().poll()[1]['status'] == 'await-runner'


def test_unknown_task(site: Site) -> None:
    site.key = 'unknown'
    assert site.poll() == (404, {'error': 'taskKey not found'})
    assert site.post('unknown')[0] == 404
