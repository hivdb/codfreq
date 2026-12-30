"""Finding FASTQ files, and the files that are made from the codon counts."""

import gzip
import json
import random
import shutil
from pathlib import Path

import pytest
from click.testing import CliRunner

from codfreq.align import align_cmd, find_paired_fastq_patterns, find_paired_fastqs, find_paired_marker
from codfreq.compress_codfreq import compress_codfreq
from codfreq.filename_helper import name_bamfile, name_codfreq, name_file, replace_ext, suggest_pair_name
from codfreq.make_response import make_response

CODFREQ = """gene,position,total,codon,count,total_quality_score
PR,1,3,CCT,2,80
PR,1,3,CCC,1,30.5
PR,2,3,CA,1,30
RT,1,1,CCC,1,40
"""
UNTRANS = [{'name': '5UTR', 'refStart': 1, 'refEnd': 4, 'consensus': 'ACGT'}]


def pairs(*filenames: str, autopairing: bool = True) -> dict[str, tuple[str, str | None]]:
    return {one['name']: one['pair'] for one in find_paired_fastq_patterns(list(filenames), autopairing)}


@pytest.mark.parametrize(
    'left, right, position',
    [('R1', 'R2', 1), ('1', '2', 0), ('R1', 'R1', -1), ('R1', 'R3', -1), ('A1', 'B2', -1), ('S11', 'S12', -1)],
)
def test_find_paired_marker(left: str, right: str, position: int) -> None:
    assert find_paired_marker(left, right) == position


def test_illumina_names() -> None:
    assert pairs('14258F_L001_R1_001.fastq.gz', '14258F_L001_R2_001.fastq.gz') == {
        '14258F_L001_001': ('14258F_L001_R1_001.fastq.gz', '14258F_L001_R2_001.fastq.gz')
    }


def test_sra_names_and_single_files() -> None:
    names = ['SRR2_2.fastq', 'SRR1_1.fastq', 'SRR2_1.fastq', 'SRR1_2.fastq', 'other.fastq']
    expected = {
        'SRR1': ('SRR1_1.fastq', 'SRR1_2.fastq'),
        'SRR2': ('SRR2_1.fastq', 'SRR2_2.fastq'),
        'other': ('other.fastq', None),
    }
    for seed in range(5):
        random.Random(seed).shuffle(names)
        assert pairs(*names) == expected


def test_names_that_are_not_pairs() -> None:
    for left, right in [
        ('SampleExample1.fastq', 'SampleExample2.fastq'),
        ('SampleExample_1.fastq', 'SampleExample_2.fastq.gz'),
        ('SampleExample_1.FASTQ.GZ', 'SampleExample_2.fastq.gz'),
    ]:
        assert set(pairs(left, right).values()) == {(left, None), (right, None)}


def test_no_autopairing() -> None:
    assert pairs('a_1.fastq', 'a_2.fastq', autopairing=False) == {
        'a_1': ('a_1.fastq', None),
        'a_2': ('a_2.fastq', None),
    }


def test_pairinfo_is_written_and_used(tmp_path: Path) -> None:
    (tmp_path / 'sub').mkdir()
    for name in ('a_1.fastq', 'a_2.fastq', 'a.merged.fastq.gz', 'notes.txt', 'sub/b.FASTQ.GZ'):
        (tmp_path / name).touch()
    found = list(find_paired_fastqs(str(tmp_path), True))
    names = {Path(one['name']).relative_to(tmp_path).as_posix(): one['n'] for one in found}
    assert names == {'a': 2, 'sub/b': 1}

    # the second time, the file decides
    (tmp_path / 'pairinfo.json').write_text(json.dumps([{'name': 'x', 'pair': ['a_1.fastq', None], 'n': 1}]))
    (only,) = find_paired_fastqs(str(tmp_path), True)
    assert only == {'name': str(tmp_path / 'x'), 'pair': (str(tmp_path / 'a_1.fastq'), None), 'n': 1}


def test_file_names() -> None:
    assert name_bamfile('dir/a', 'ref') == 'dir/a.ref.bam'
    assert name_bamfile('dir/a', 'ref', is_trimmed=False) == 'dir/a.ref.orig.bam'
    assert name_codfreq('dir/a') == 'dir/a.codfreq'
    assert suggest_pair_name(('dir/a_1.fastq', 'dir/a_2.fastq'), ('_', 1, 0, 0)) == 'dir/a'
    assert suggest_pair_name(('dir/a_1.fastq.gz', None), ('', -1, -1, -1)) == 'dir/a_1'
    assert name_file(('a_1.fastq', None), ('', -1, -1, -1), '.txt') == 'a_1.txt'
    assert replace_ext('dir/a.bam', '.txt') == 'dir/a.txt'
    assert replace_ext('dir/a.bam', '.txt', name_only=True) == 'a.txt'


def test_old_profiles_are_refused(tmp_path: Path) -> None:
    profile = tmp_path / 'old.json'
    profile.write_text('{"version": "20200101"}')
    result = CliRunner().invoke(align_cmd, [str(tmp_path), '-p', 'minimap2', '-r', str(profile)])
    assert result.exit_code != 0
    assert 'Incompatible profile' in result.output


@pytest.mark.parametrize('log_format', ['text', 'json'])
def test_compress(log_format: str, tmp_path: Path) -> None:
    if shutil.which('pigz') is None:
        pytest.skip('pigz is not installed')
    for name in ('a', 'b'):
        (tmp_path / f'{name}.codfreq').write_text(CODFREQ, encoding='utf-8-sig')
    (tmp_path / 'a.untrans.json').write_text(json.dumps(UNTRANS))
    (tmp_path / 'c.untrans.json').write_text(json.dumps(UNTRANS))  # no codon counts, so no output
    result = CliRunner().invoke(compress_codfreq, [str(tmp_path), '--log-format', log_format])
    assert result.exit_code == 0, result.output
    outputs = {path.name: gzip.decompress(path.read_bytes()).decode() for path in tmp_path.glob('*.gz')}
    assert outputs == {
        'a.codfreq.gz': (
            '\ufeff# --- untranslated regions begin ---\n'
            '# 5UTR 1..4: ACGT\n'
            '# --- untranslated regions end ---\n' + CODFREQ
        ),
        'b.codfreq.gz': '\ufeff' + CODFREQ,
    }


def test_response(tmp_path: Path) -> None:
    (tmp_path / 'a.codfreq').write_text(CODFREQ, encoding='utf-8-sig')
    (tmp_path / 'a.untrans.json').write_text(json.dumps(UNTRANS))
    result = CliRunner().invoke(make_response, [str(tmp_path), 'tasks/key'])
    assert result.exit_code == 0, result.output
    response = json.loads((tmp_path / 'response.json').read_text())
    assert response.pop('lastUpdatedAt')
    assert response == {
        'taskKey': 'key',
        'status': 'success',
        'codfreqs': [
            {
                'name': 'a.codfreq',
                'untranslatedRegions': UNTRANS,
                'allReads': [
                    {
                        'gene': 'PR',
                        'position': 1,
                        'totalReads': 3,
                        'allCodonReads': [
                            {'codon': 'CCT', 'reads': 2, 'totalQualityScore': 80.0},
                            {'codon': 'CCC', 'reads': 1, 'totalQualityScore': 30.5},
                        ],
                    },
                    {
                        'gene': 'RT',
                        'position': 1,
                        'totalReads': 1,
                        'allCodonReads': [{'codon': 'CCC', 'reads': 1, 'totalQualityScore': 40.0}],
                    },
                ],
            }
        ],
    }
