"""Stack with the roles that the workflow ``deploy.yml`` uses on AWS."""

import aws_cdk as cdk
from aws_cdk import aws_iam as iam
from constructs import Construct

from settings import Settings

ISSUER = 'token.actions.githubusercontent.com'
REPOSITORY = 'hivdb/codfreq'
#: The same repository if GitHub adds its immutable IDs to the subject
REPOSITORY_WITH_IDS = 'hivdb@17627826/codfreq@138085971'


class GitHubStack(cdk.Stack):
    """One role for each environment of the repository on GitHub.

    A job gets a role for an hour, without a stored key, and only if GitHub let it
    use the environment.
    """

    def __init__(
        self, scope: Construct, construct_id: str, settings: Settings, environments: list[str], create_provider: bool
    ) -> None:
        super().__init__(
            scope,
            construct_id,
            env=cdk.Environment(account=settings.account, region=settings.region),
            termination_protection=True,
            description='Roles for the deployment of CodFreq with GitHub Actions',
        )
        self.settings = settings
        provider = f'arn:{self.partition}:iam::{settings.account}:oidc-provider/{ISSUER}'
        if create_provider:
            # An account can have only one for each address
            resource = iam.CfnOIDCProvider(
                self, 'Provider', url=f'https://{ISSUER}', client_id_list=['sts.amazonaws.com']
            )
            resource.apply_removal_policy(cdk.RemovalPolicy.RETAIN)
            provider = resource.attr_arn
        for name in environments:
            self._create_role(name, provider)

    def _create_role(self, environment: str, provider: str) -> None:
        settings = self.settings
        subjects = [f'repo:{one}:environment:{environment}' for one in (REPOSITORY, REPOSITORY_WITH_IDS)]
        role = iam.Role(
            self,
            f'Role-{environment}',
            role_name=f'CodFreqDeploy-{environment}',
            assumed_by=iam.WebIdentityPrincipal(
                provider, {'StringEquals': {f'{ISSUER}:aud': 'sts.amazonaws.com', f'{ISSUER}:sub': subjects}}
            ),
        )
        repository = self.format_arn(service='ecr', resource='repository', resource_name=settings.image_repository)
        push = [
            'ecr:BatchCheckLayerAvailability',
            'ecr:BatchGetImage',
            'ecr:CompleteLayerUpload',
            'ecr:GetDownloadUrlForLayer',
            'ecr:InitiateLayerUpload',
            'ecr:PutImage',
            'ecr:UploadLayerPart',
        ]
        # Made by "cdk bootstrap"
        qualifier = cdk.DefaultStackSynthesizer.DEFAULT_QUALIFIER
        prefix = f'arn:{self.partition}:iam::{settings.account}:role/cdk-{qualifier}'
        cdk_roles = [
            f'{prefix}-{one}-role-{settings.account}-{settings.region}'
            for one in ('deploy', 'file-publishing', 'lookup')
        ]
        for actions, resources in (
            (['ecr:GetAuthorizationToken'], ['*']),
            (push, [repository]),
            (['sts:AssumeRole'], cdk_roles),
        ):
            role.add_to_principal_policy(iam.PolicyStatement(actions=actions, resources=resources))
