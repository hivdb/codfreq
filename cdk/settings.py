"""Settings of an environment, read from ``environments/<name>.toml``."""

import tomllib
from collections.abc import Callable
from dataclasses import MISSING, dataclass, fields
from pathlib import Path

ENVIRONMENTS = Path(__file__).parent / 'environments'


@dataclass(frozen=True, kw_only=True)
class Settings:
    """What can differ between environments."""

    account: str
    region: str
    #: First part of the names of the resources in the stack
    name_prefix: str
    #: Existing bucket with the tasks and the profiles
    bucket: str
    #: Existing ECS cluster
    cluster: str
    subnets: list[str]
    security_groups: list[str]
    #: Existing ECR repository in the same account and region
    image_repository: str
    #: The workflow ``deploy.yml`` uses the commit, so it is in no file
    image_tag: str
    #: CPU units, 1024 are one vCPU
    runner_cpu: int
    #: Memory in MiB
    runner_memory: int
    #: Disk in GiB
    runner_disk: int
    log_retention_days: int
    #: Refuse to delete the stack
    protect: bool = False
    #: Replace the profiles in the bucket with those of this repository. An
    #: environment that shares the bucket of production must not do this.
    upload_profiles: bool = False
    #: Existing custom domain of API Gateway to point to the API of this stack
    domain: str = ''

    def __post_init__(self) -> None:
        """Find mistakes before the deployment does.

        :raises ValueError: if a value is not possible
        """
        for one in fields(self):
            value = getattr(self, one.name)
            if value == one.default:
                continue
            expected = list if one.type == list[str] else one.type
            if type(value) is not expected or value in ('', []):
                raise ValueError(f'invalid value of {one.name}: {value!r}')
        if not 21 <= self.runner_disk <= 200:
            raise ValueError('runner_disk must be between 21 and 200 GiB')


def load_settings(name: str, get_override: Callable[[str], str | None] = lambda _: None) -> Settings:
    """Load the settings of an environment.

    :param name: name of the file in ``environments``
    :param get_override: returns the value to use instead of the one in the file, or ``None``
    :raises ValueError: if the environment or a setting is unknown, missing or invalid
    """
    path = ENVIRONMENTS / f'{name}.toml'
    known = sorted(one.stem for one in ENVIRONMENTS.glob('*.toml'))
    if name not in known:
        raise ValueError(f'unknown environment {name!r}, use one of {", ".join(known)}')
    values = tomllib.loads(path.read_text())
    types = {one.name: one.type for one in fields(Settings)}
    for key, type_ in types.items():
        text = get_override(key)
        if text is None:
            continue
        if type_ is int:
            values[key] = int(text)
        elif type_ is bool:
            if text not in ('true', 'false'):
                raise ValueError(f'{key} must be true or false')
            values[key] = text == 'true'
        elif type_ == list[str]:
            values[key] = text.split(',')
        else:
            values[key] = text
    unknown = values.keys() - types.keys()
    missing = {one.name for one in fields(Settings) if one.default is MISSING} - values.keys()
    if unknown or missing:
        raise ValueError(f'{path.name}: unknown {sorted(unknown)}, missing {sorted(missing)}')
    return Settings(**values)
