"""Damaged FASTQ files, programs that fail, and the script on AWS.

In all cases the reason must reach the user, and the website must not wait forever.
"""

import gzip
import json
import os
import random
import subprocess
from collections.abc import Callable
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from codfreq.align import align_cmd
from codfreq.cmdwrappers.base import execute
from codfreq.cmdwrappers.fastp import has_long_reads
from codfreq.cmdwrappers.minimap2 import minimap2_align
from codfreq.errors import CodFreqError, CommandError, explain_fastp_error, find_fastq_problem

ROOT = Path(__file__).parents[1]
HIV1 = ROOT / 'profiles' / 'HIV1.json'


def make_fastq(count: int = 100, newline: str = '\n') -> bytes:
    rng = random.Random(count)
    reads = (f'@read{i}\n{"".join(rng.choices("ACGT", k=60))}\n+\n{"I" * 60}\n' for i in range(count))
    return ''.join(reads).replace('\n', newline).encode()


GOOD = make_fastq()
Damage = Callable[[bytes], bytes]


@pytest.mark.parametrize(
    'content', [GOOD, b'', GOOD + b'\n\n', GOOD[:-1], make_fastq(newline='\r\n'), GOOD.replace(b'+\n', b'+again\n')]
)
def test_good_files(content: bytes, tmp_path: Path) -> None:
    path = tmp_path / 'a.fastq'
    path.write_bytes(content)
    assert find_fastq_problem(str(path)) == (100 if content else 0, None)


@pytest.mark.parametrize(
    'name, damage, good_reads, message',
    [
        ('a.fastq', lambda text: text[:-30] + b'\0' * 100_000, 99, 'read 100 contains empty (NUL) bytes'),
        ('a.fastq', lambda text: text + b'\0' * 100, 100, 'read 101 contains empty (NUL) bytes'),
        ('a.fastq', lambda text: text[:-30], 99, 'read 100 has 60 bases but 31 quality scores'),
        ('a.fastq', lambda text: text[:-80], 99, 'read 100 ends too early'),
        ('a.fastq', lambda text: text.replace(b'+\n', b'', 1), 0, 'read 1 has no "+" in its third line'),
        ('a.fastq', lambda text: b'<html></html>\n' * 8, 0, 'read 1 does not start with "@"'),
        ('a.fastq.gz', lambda text: text, 0, 'not a valid gzip file'),
        ('a.fastq.gz', lambda text: gzip.compress(text)[:-9], None, 'the compressed file ends too early'),
        ('a.FASTQ.GZ', lambda text: gzip.compress(text)[:200] + b'\xff' * 99, None, 'the compressed data are damaged'),
    ],
)
def test_damaged_files(name: str, damage: Damage, good_reads: int | None, message: str, tmp_path: Path) -> None:
    path = tmp_path / name
    path.write_bytes(damage(GOOD))
    count, problem = find_fastq_problem(str(path))
    assert problem is not None and message in problem
    assert good_reads in (None, count)


def test_error_names_the_damaged_file(tmp_path: Path) -> None:
    paths = [tmp_path / 'a_1.fastq', tmp_path / 'a_2.fastq']
    paths[0].write_bytes(GOOD)
    paths[1].write_bytes(GOOD[:-30])
    message = explain_fastp_error(CommandError('fastp', 'ERROR'), *map(str, paths)).message
    assert message.startswith('Damaged FASTQ file. a_2.fastq: read 100 has')
    assert 'a_1' not in message and str(tmp_path) not in message
    paths[1].write_bytes(make_fastq(90))
    message = explain_fastp_error(CommandError('fastp', 'ERROR'), *map(str, paths)).message
    assert message.endswith('different numbers of reads: a_1.fastq has 100, a_2.fastq has 90.')


def test_error_of_the_program_if_the_files_are_good(tmp_path: Path) -> None:
    (tmp_path / 'a.fastq').write_bytes(GOOD)
    error = CommandError('fastp', 'Loading\nERROR: disk is full\n\n')
    assert explain_fastp_error(error, str(tmp_path / 'a.fastq'), None) is error
    assert error.message == 'fastp failed: ERROR: disk is full'


@pytest.mark.parametrize('output, reason', [('', 'no message'), ('a\nb\n', 'b'), ('Error\0: \x1b1\nbye', 'Error: 1')])
def test_reason_of_a_command(output: str, reason: str) -> None:
    assert CommandError('ivar', output).message == f'ivar failed: {reason}'


def test_output_that_is_no_text() -> None:
    with pytest.raises(CodFreqError, match='^sh failed: ERROR'):
        execute(['sh', '-c', r'printf "ERROR \377\376" >&2; exit 3'])
    assert execute(['printf', 'yes']) == ('yes', '')


def test_crash_of_a_command() -> None:
    with pytest.raises(CodFreqError, match=r'^sh failed: error: it crashed \(SIGSEGV\)$'):
        execute(['sh', '-c', 'echo "Detecting adapters" >&2; kill -SEGV $$'])


@pytest.fixture(autouse=True)
def current_folder(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """fastp writes its report to the current folder"""
    monkeypatch.chdir(tmp_path)


def run(workdir: Path, *options: str) -> Result:
    return CliRunner().invoke(align_cmd, [str(workdir), '-p', 'minimap2', '-r', str(HIV1), '--workers', '1', *options])


def put_program(name: str, script: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Put a shell script before the program of the same name"""
    folder = tmp_path / 'programs'
    folder.mkdir(exist_ok=True)
    (folder / name).write_text(f'#!/bin/sh\n{script}\n')
    (folder / name).chmod(0o755)
    monkeypatch.setenv('PATH', f'{folder}{os.pathsep}{os.environ["PATH"]}')


def test_messages_of_the_command(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    put_program('fastp', 'echo "ERROR: bad" >&2; exit 255', tmp_path, monkeypatch)
    workdir = tmp_path / 'reads'
    workdir.mkdir()
    (workdir / 'a.fastq').write_bytes(GOOD[:-30] + b'\0' * 100)
    result = run(workdir)
    assert result.exit_code == 1
    assert 'Error: Damaged FASTQ file. a.fastq: read 100 contains empty (NUL) bytes' in result.output
    result = run(workdir, '--log-format', 'json')
    assert result.exit_code == 1
    event = json.loads(result.stdout.splitlines()[-1])
    assert event['op'] == 'error'
    assert event['message'].startswith('Damaged FASTQ file. a.fastq')


@pytest.mark.parametrize(
    'length, files, config, is_searched',
    [
        (2000, 1, {}, True),
        (2001, 1, {}, False),
        (2001, 1, {'adapter_sequence': 'auto'}, False),
        # an adapter that the user knows is always cut
        (2001, 1, {'adapter_sequence': 'ACGTACGT'}, True),
        (2001, 1, {'disable_adapter_trimming': True}, False),
        # the adapters of pairs are found by their overlap
        (2001, 2, {}, True),
    ],
)
def test_no_search_for_adapters_in_long_reads(
    length: int, files: int, config: dict, is_searched: bool, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # fastp does nothing, the run ends when its output is missing
    put_program('fastp', f'echo "$@" > {tmp_path}/options; exit 1', tmp_path, monkeypatch)
    workdir = tmp_path / 'reads'
    workdir.mkdir()
    for num in range(files):
        long_read = b'\n'.join([b'@long', b'G' * length, b'+', b'I' * length, b''])
        (workdir / f'a_{num + 1}.fastq').write_bytes(GOOD + long_read)
    (workdir / 'fastp-config.json').write_text(json.dumps(config))
    result = run(workdir, '--log-format', 'json')
    events = [json.loads(line) for line in result.stdout.splitlines()]
    warnings = [event['message'] for event in events if event['op'] == 'warning']
    options = (tmp_path / 'options').read_text().split()
    assert ('-A' not in options) == is_searched
    # the user is told if this was not the choice of the user
    if is_searched or config.get('disable_adapter_trimming'):
        assert not warnings
    else:
        assert len(warnings) == 1 and warnings[0].startswith('Sample "a_1": adapter trimming')
        assert 'Warning: ' + warnings[0] in run(workdir).stderr


def test_long_reads_do_not_affect_other_samples(tmp_path: Path) -> None:
    """Adapter trimming is only turned off for the sample with long reads, whichever comes first"""
    workdir = tmp_path / 'reads'
    workdir.mkdir()
    long_read = b'\n'.join([b'@long', b'ACGT' * 600, b'+', b'I' * 2400, b''])
    for name, content in (('a', GOOD), ('b', GOOD + long_read), ('c', GOOD)):
        (workdir / f'{name}.fastq').write_bytes(content)
    result = run(workdir, '--log-format', 'json')
    assert result.exit_code == 0
    events = [json.loads(line) for line in result.stdout.splitlines() if line.startswith('{')]
    assert [event['message'] for event in events if event['op'] == 'warning'] == [
        'Sample "b": adapter trimming was turned off for this sample, because it has reads longer than 2,000 bases '
        'and no adapter sequence was given. Other samples are not affected.'
    ]
    commands = {path.name[0]: path.read_text().splitlines()[0].split() for path in workdir.glob('*fastp*.log')}
    assert {name: '-A' in command for name, command in commands.items()} == {'a': False, 'b': True, 'c': False}


def test_damaged_file_is_left_to_fastp(tmp_path: Path) -> None:
    path = tmp_path / 'a.fastq.gz'
    for content in (b'', b'no gzip', gzip.compress(GOOD)[:-9], gzip.compress(GOOD)[:200] + b'\xff' * 99):
        path.write_bytes(content)
        assert not has_long_reads(str(path))


def test_old_profile(tmp_path: Path) -> None:
    (tmp_path / 'old.json').write_text('{"version": "1"}')
    options = ['-p', 'minimap2', '-r', str(tmp_path / 'old.json'), '--log-format', 'json']
    result = CliRunner().invoke(align_cmd, [str(tmp_path), *options])
    assert result.exit_code == 1
    assert json.loads(result.stdout)['message'].startswith('Incompatible profile')


def make_reads(quality: str, seed: int) -> str:
    rng = random.Random(seed)
    return ''.join(f'@r{i}\n{"".join(rng.choices("ACGT", k=100))}\n+\n{quality * 100}\n' for i in range(200))


@pytest.mark.parametrize(
    'files, config, message',
    [
        (
            {'a.fastq': make_reads('"', 1)},
            {},
            'a: no reads are left after filtering (200 low quality); turn off quality filtering',
        ),
        ({'a.fastq': make_reads('"', 1)}, {'disable_quality_filtering': True}, None),
        (
            {'a.fastq': make_reads('I', 1)},
            {'length_required': 101},
            'a: no reads are left after filtering (200 too short); check the adapter sequence',
        ),
        ({'a.fastq': ''}, {}, 'a: the FASTQ file has no reads.'),
        (
            {'a_1.fastq': make_reads('I', 1), 'a_2.fastq': make_reads('I', 2)},
            {},
            'no reads are left because no read pairs overlap',
        ),
        ({'a_1.fastq': make_reads('I', 1), 'a_2.fastq': make_reads('I', 2)}, {'include_unmerged': True}, None),
    ],
)
def test_no_reads_left(files: dict[str, str], config: dict[str, bool], message: str | None, tmp_path: Path) -> None:
    """These samples had an empty result and no error"""
    workdir = tmp_path / 'reads'
    workdir.mkdir()
    for name, text in files.items():
        (workdir / name).write_text(text)
    (workdir / 'fastp-config.json').write_text(json.dumps(config))
    result = run(workdir, '--log-format', 'json')
    events = [json.loads(line) for line in result.stdout.splitlines() if line.startswith('{')]
    errors = [event['message'] for event in events if event['op'] == 'error']
    if message is None:
        assert (result.exit_code, errors) == (0, [])
    else:
        assert result.exit_code == 1
        assert len(errors) == 1 and message in errors[0]


def test_empty_sample_among_others(tmp_path: Path) -> None:
    """A negative control without reads does not stop the other samples"""
    workdir = tmp_path / 'reads'
    workdir.mkdir()
    (workdir / 'control.fastq').write_text('')
    (workdir / 'sample.fastq').write_bytes(GOOD)
    result = run(workdir, '--log-format', 'json')
    assert result.exit_code == 0
    assert '"op": "error"' not in result.stdout
    message = 'control: the FASTQ file has no reads.'
    assert json.dumps({'op': 'warning', 'message': message}) in result.stdout.splitlines()
    assert (workdir / 'control.codfreq').exists() and (workdir / 'sample.codfreq').exists()


def test_minimap2_fails(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Without the exit code of minimap2, the sample looks like one without reads"""
    put_program('minimap2', 'echo "ERROR: no memory" >&2; exit 1', tmp_path, monkeypatch)
    put_program('samtools', 'cat > /dev/null', tmp_path, monkeypatch)
    with pytest.raises(CommandError, match='^minimap2 failed: ERROR: no memory$'):
        minimap2_align('ref.fasta', 'a.fastq', '', str(tmp_path / 'a.bam'))


AWS = r"""
case "$2" in
  ls) echo "2026-01-01 00:00:00 9 a.fastq";;
  cp) case "$3" in
        */profiles/*) echo '{}' > "$4"; echo "download: $3 to $4";;
        *) : > "$4/a.fastq"; echo "download: $3 to $4";;
      esac;;
  sync) echo "upload: a to b";;
esac
"""


@pytest.mark.parametrize(
    'program, script, messages',
    [
        (None, '', []),
        # the reason comes first, the controller shows only this one
        ('fastq2codfreq', 'echo \'{"op": "error", "message": "bad"}\'; exit 1', ['bad', 'stopped unexpectedly']),
        ('fastq2codfreq', 'exit 137', ['stopped unexpectedly']),
        ('make-response', 'exit 1', ['stopped unexpectedly']),
        ('compress-codfreq', 'exit 1', ['stopped unexpectedly']),
    ],
)
def test_script_on_aws(
    program: str | None, script: str, messages: list[str], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """It always ends with "done" or "error", otherwise the website waits forever"""
    for name in ('fastq2codfreq', 'make-response', 'compress-codfreq', 'zip'):
        put_program(name, 'true', tmp_path, monkeypatch)
    put_program('aws', AWS, tmp_path, monkeypatch)
    if program:
        put_program(program, script, tmp_path, monkeypatch)
    temporary = tmp_path / 'tmp'
    temporary.mkdir()
    monkeypatch.setenv('TMPDIR', str(temporary))
    command = ['bash', str(ROOT / 'bin' / 'align-all-s3'), '-r', 'test-errors.json', '-p', 'tasks/1/']
    process = subprocess.run(command, capture_output=True, text=True)
    events = [json.loads(line) for line in process.stdout.splitlines()]
    errors = [event['message'] for event in events if event['op'] == 'error']
    assert len(errors) == len(messages) and all(part in one for part, one in zip(messages, errors))
    assert (process.returncode == 0) == (not messages) == (events[-1]['op'] == 'done')
    assert list(temporary.iterdir()) == []
