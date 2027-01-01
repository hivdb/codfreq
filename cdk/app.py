"""CDK app. ``cdk deploy -c env=staging -c image_tag=<tag>`` or ``cdk deploy -c env=github``"""

import aws_cdk as cdk

from github import GitHubStack
from settings import ENVIRONMENTS, load_settings
from stack import CodFreqStack


def main() -> None:
    """Create the stack of the environment in the context value ``env``."""
    app = cdk.App()
    name = app.node.try_get_context('env')
    if not name:
        raise SystemExit('choose an environment: -c env=staging')

    def get_override(key: str) -> str | None:
        value = app.node.try_get_context(key)
        return None if value is None else str(value)

    if name == 'github':
        names = sorted(path.stem for path in ENVIRONMENTS.glob('*.toml'))
        settings = load_settings('prod', {'image_tag': 'unused'}.get)
        GitHubStack(app, 'CodFreqGitHubStack', settings, names, app.node.try_get_context('provider') != 'existing')
        app.synth()
        return

    try:
        settings = load_settings(name, get_override)
    except ValueError as error:
        raise SystemExit(str(error)) from error
    CodFreqStack(app, f'{settings.name_prefix}Stack', settings)
    app.synth()


if __name__ == '__main__':
    main()
