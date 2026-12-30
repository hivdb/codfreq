"""Run the complete pipeline, from FASTQ to the files that users get."""

import gzip
import json
import lzma
import os
import shutil
import subprocess
from pathlib import Path

from .common import DATA, PROFILES

EXAMPLES = PROFILES.parent / 'examples'
SCRIPT = PROFILES.parent / 'bin' / 'align-all-local'
PROGRAMS = ('fastq2codfreq', 'compress-codfreq', 'fastp', 'minimap2', 'samtools', 'ivar', 'cutadapt', 'pigz')

# Name: (SRA run, profile, one FASTQ file or two, settings from examples/)
PIPELINES: dict[str, tuple[str, str, int, list[str]]] = {
    'hiv1_paired': ('SRR8676686', 'HIV1', 2, ['fastp-config.json']),
    'hiv1_single': ('SRR8676686', 'HIV1', 1, []),
    'sars2_cutadapt': (
        'ERR9595748',
        'SARS2',
        2,
        ['fastp-config.json', 'cutadapt-config.json', 'primers3.fa', 'primers5.fa'],
    ),
    'sars2_ivar': ('ERR9595748', 'SARS2', 2, ['fastp-config.json', 'ivar-trim-config.json', 'primers.bed']),
    'sudan_paired': ('SRR30752807', 'SEV', 2, ['fastp-config.json']),
}


# Test this Docker image instead of the installed programs
IMAGE = os.environ.get('CODFREQ_IMAGE')


def missing_programs() -> list[str]:
    if IMAGE:
        return []
    return [name for name in PROGRAMS if shutil.which(name) is None]


def prepare(name: str, workdir: Path) -> Path:
    """Write the FASTQ and setting files of a pipeline.

    :returns: path of the profile
    """
    run, profile, num_files, settings = PIPELINES[name]
    for i in range(1, num_files + 1):
        fastq = lzma.decompress((DATA / 'fastq' / f'{run}_{i}.fastq.xz').read_bytes())
        with gzip.open(workdir / f'{run}_{i}.fastq.gz', 'wb') as fp:
            fp.write(fastq)
    for setting in settings:
        shutil.copy(EXAMPLES / setting, workdir)
    return PROFILES / f'{profile}.json'


def run_pipeline(name: str, workdir: Path) -> str:
    """Return the content of the .codfreq.gz file."""
    profile = prepare(name, workdir)
    command: list[str]
    if IMAGE:
        # like bin-wrapper/align-all-docker
        command = ['docker', 'run', '--rm']
        command += ['--mount', f'type=bind,source={profile},target=/tmp/profile.json']
        command += ['--mount', f'type=bind,source={workdir},target=/fastqfiles']
        command += [IMAGE, 'bin/align-all-local', '-r', '/tmp/profile.json', '-d', '/fastqfiles']
    else:
        # The script changes to its parent folder, where fastp writes its reports
        app = workdir / 'app' / 'bin'
        app.mkdir(parents=True)
        command = ['bash', shutil.copy(SCRIPT, app), '-r', str(profile), '-d', str(workdir)]
    subprocess.run(command, check=True, capture_output=True)
    (output,) = workdir.glob('*.codfreq.gz')
    with gzip.open(output, 'rt', encoding='utf-8-sig', newline='') as fp:
        return fp.read()


def load_expected() -> dict[str, str]:
    return json.loads(lzma.decompress((DATA / 'pipeline.json.xz').read_bytes()))
