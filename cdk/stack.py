"""Stack with the controller (API Gateway and Lambda) and the runner (Fargate)."""

from pathlib import Path

import aws_cdk as cdk
from aws_cdk import aws_apigateway as apigateway
from aws_cdk import aws_ecr as ecr
from aws_cdk import aws_ecs as ecs
from aws_cdk import aws_iam as iam
from aws_cdk import aws_lambda as lambda_
from aws_cdk import aws_logs as logs
from constructs import Construct

from settings import Settings

CONTROLLER = Path(__file__).parents[1] / 'lambda-controller'
CONTAINER = 'codfreq-runner'


class CodFreqStack(cdk.Stack):
    """Everything that a new version of codfreq replaces.

    The bucket, the cluster, the network and the image repository exist already.
    The stack only refers to them, so it can never delete them.
    """

    def __init__(self, scope: Construct, construct_id: str, settings: Settings) -> None:
        super().__init__(
            scope,
            construct_id,
            env=cdk.Environment(account=settings.account, region=settings.region),
            termination_protection=settings.protect,
            description='CodFreq controller and runner',
        )
        self.settings = settings
        cdk.Tags.of(self).add('Category', settings.name_prefix)
        log_group = self._create_log_group('RunnerLogs', f'/ecs/{settings.name_prefix}-runner')
        task = self._create_runner(log_group)
        controller = self._create_controller(task, log_group)
        self._create_api(controller)

    def _create_log_group(self, construct_id: str, name: str) -> logs.LogGroup:
        policy = cdk.RemovalPolicy.RETAIN if self.settings.protect else cdk.RemovalPolicy.DESTROY
        group = logs.LogGroup(self, construct_id, log_group_name=name, removal_policy=policy)
        resource = group.node.default_child
        assert isinstance(resource, logs.CfnLogGroup)
        resource.retention_in_days = self.settings.log_retention_days
        return group

    def _allow_bucket(self, role: iam.IGrantable) -> None:
        """Allow to read tasks and profiles, and to write tasks.

        :param role: role of the controller or the runner
        """
        bucket = f'arn:{self.partition}:s3:::{self.settings.bucket}'
        # Without s3:ListBucket, S3 answers 403 for an object that does not exist, not
        # 404. A condition on the prefix would have the same effect.
        for actions, resources in (
            (['s3:ListBucket'], [bucket]),
            (['s3:GetObject'], [f'{bucket}/tasks/*', f'{bucket}/profiles/*']),
            (['s3:PutObject'], [f'{bucket}/tasks/*']),
        ):
            role.grant_principal.add_to_principal_policy(iam.PolicyStatement(actions=actions, resources=resources))

    def _create_runner(self, log_group: logs.LogGroup) -> ecs.FargateTaskDefinition:
        settings = self.settings
        task = ecs.FargateTaskDefinition(
            self,
            'Runner',
            family=f'{settings.name_prefix}-runner',
            cpu=settings.runner_cpu,
            memory_limit_mib=settings.runner_memory,
            ephemeral_storage_gib=settings.runner_disk,
            # fastp and minimap2 are only in the image for x86-64
            runtime_platform=ecs.RuntimePlatform(
                cpu_architecture=ecs.CpuArchitecture.X86_64,
                operating_system_family=ecs.OperatingSystemFamily.LINUX,
            ),
        )
        repository = ecr.Repository.from_repository_name(self, 'Repository', settings.image_repository)
        task.add_container(
            CONTAINER,
            container_name=CONTAINER,
            image=ecs.ContainerImage.from_ecr_repository(repository, settings.image_tag),
            environment={'CODFREQ_BUCKET': settings.bucket},
            # The controller reads the progress from the stream ecs/<container>/<task ID>
            logging=ecs.LogDrivers.aws_logs(stream_prefix='ecs', log_group=log_group),
        )
        self._allow_bucket(task.task_role)
        return task

    def _create_controller(self, task: ecs.FargateTaskDefinition, log_group: logs.LogGroup) -> lambda_.Function:
        settings = self.settings
        name = f'{settings.name_prefix}Dispatch'
        controller = lambda_.Function(
            self,
            'Controller',
            function_name=name,
            description='Controller of the CodFreq runner',
            runtime=lambda_.Runtime.PYTHON_3_13,
            code=lambda_.Code.from_asset(str(CONTROLLER), exclude=['*', '!main.py']),
            handler='main.dispatch',
            # Like the function that was made by hand. Memory also sets the CPU: with
            # it, zipping large results still took up to 24 seconds.
            timeout=cdk.Duration.seconds(120),
            memory_size=1024,
            tracing=lambda_.Tracing.ACTIVE,
            log_group=self._create_log_group('ControllerLogs', f'/aws/lambda/{name}'),
            environment={
                'S3_BUCKET': settings.bucket,
                'ECS_REGION': settings.region,
                'ECS_CLUSTER': settings.cluster,
                # With the revision: the controller and the runner change together
                'ECS_TASK_DEFINITION': task.task_definition_arn,
                'ECS_CONTAINER': CONTAINER,
                'ECS_LOG_GROUP': log_group.log_group_name,
                'ECS_SUBNETS': ','.join(settings.subnets),
                'ECS_SECURITY_GROUPS': ','.join(settings.security_groups),
            },
        )
        self._allow_bucket(controller)
        cluster = self.format_arn(service='ecs', resource='cluster', resource_name=settings.cluster)
        controller.add_to_role_policy(
            iam.PolicyStatement(
                actions=['ecs:RunTask'],
                resources=[task.task_definition_arn],
                conditions={'ArnEquals': {'ecs:cluster': cluster}},
            )
        )
        tasks = self.format_arn(service='ecs', resource='task', resource_name=f'{settings.cluster}/*')
        controller.add_to_role_policy(iam.PolicyStatement(actions=['ecs:DescribeTasks'], resources=[tasks]))
        roles = [task.task_role.role_arn, task.obtain_execution_role().role_arn]
        controller.add_to_role_policy(
            iam.PolicyStatement(
                actions=['iam:PassRole'],
                resources=roles,
                conditions={'StringEquals': {'iam:PassedToService': 'ecs-tasks.amazonaws.com'}},
            )
        )
        controller.add_to_role_policy(
            iam.PolicyStatement(actions=['logs:GetLogEvents'], resources=[log_group.log_group_arn])
        )
        return controller

    def _create_api(self, controller: lambda_.Function) -> None:
        cors = apigateway.CorsOptions(
            allow_origins=['*'],
            allow_methods=['POST', 'OPTIONS'],
            allow_headers=apigateway.Cors.DEFAULT_HEADERS,
        )
        api = apigateway.RestApi(
            self,
            'Api',
            rest_api_name=f'{self.settings.name_prefix}API',
            deploy_options=apigateway.StageOptions(stage_name='prod'),
            endpoint_types=[apigateway.EndpointType.REGIONAL],
            cloud_watch_role=False,
        )
        handler = api.root.add_resource('{handler}', default_cors_preflight_options=cors)
        handler.add_method('POST', apigateway.LambdaIntegration(controller))
        # Browsers hide errors without these headers
        for name, type_ in (
            ('Errors4xx', apigateway.ResponseType.DEFAULT_4_XX),
            ('Errors5xx', apigateway.ResponseType.DEFAULT_5_XX),
        ):
            api.add_gateway_response(
                name,
                type=type_,
                response_headers={
                    'Access-Control-Allow-Origin': "'*'",
                    'Access-Control-Allow-Methods': "'POST,OPTIONS'",
                    'Access-Control-Allow-Headers': f"'{','.join(apigateway.Cors.DEFAULT_HEADERS)}'",
                },
            )
        cdk.CfnOutput(self, 'ApiUrl', value=api.url, description='Address for the website')
