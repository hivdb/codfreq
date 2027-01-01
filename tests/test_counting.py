"""Properties that the codon counts must have, whatever the alignment method is."""

import csv
import io
from collections import defaultdict
from pathlib import Path

import pytest

from .regression.common import READ_SETS, load_profile, load_xz, run_sam
from .regression.crafted_cases import SamBuilder

PR = 2253


def read_rows(codfreq: str) -> list[dict[str, str]]:
    return list(csv.DictReader(io.StringIO(codfreq)))


def count(sam: SamBuilder, tmp_path: Path) -> list[dict[str, str]]:
    return read_rows(run_sam(sam.text, sam.profile, str(tmp_path))[0])


def test_codons_of_a_read(tmp_path: Path) -> None:
    sam = SamBuilder('HIV1').add(PR, PR + 8, copies=3).add(PR, PR + 8, (PR + 3, 'sub', 'AAA'), copies=2)
    rows = [row for row in count(sam, tmp_path) if row['gene'] == 'PR']
    ref = sam.ref[PR - 1 : PR + 8]
    assert [(row['position'], row['codon'], row['count'], row['total']) for row in rows] == [
        ('1', ref[:3], '5', '5'),
        ('2', 'AAA', '2', '5'),
        ('2', ref[3:6], '3', '5'),
        ('3', ref[6:], '5', '5'),
    ]
    assert rows[0]['total_quality_score'] == str(40 * 5)


def test_incomplete_codons_are_not_counted(tmp_path: Path) -> None:
    sam = SamBuilder('HIV1').add(PR + 1, PR + 7)
    assert [row['position'] for row in count(sam, tmp_path) if row['gene'] == 'PR'] == ['2']


def test_a_gene_of_two_ranges(tmp_path: Path) -> None:
    """The second exon of tat continues the numbering of the first."""
    sam = SamBuilder('HIV1').add(6044, 6046).add(8380, 8382)
    assert [row['position'] for row in count(sam, tmp_path) if row['gene'] == 'tat'] == ['72', '73']


@pytest.mark.parametrize('name', READ_SETS)
def test_totals_and_order(name: str, tmp_path: Path) -> None:
    profile, _ = READ_SETS[name]
    rows = read_rows(run_sam(load_xz(f'{name}.sam.xz'), profile, str(tmp_path))[0])
    counts: dict[tuple[str, int], int] = defaultdict(int)
    totals: dict[tuple[str, int], set[int]] = defaultdict(set)
    codons = [(row['gene'], int(row['position']), row['codon']) for row in rows]
    for row in rows:
        key = row['gene'], int(row['position'])
        counts[key] += int(row['count'])
        totals[key].add(int(row['total']))
    assert {key: {value} for key, value in counts.items()} == totals
    assert len(codons) == len(set(codons))

    genes: list[str] = [str(one['geneName']) for one in load_profile(profile)['fragmentConfig'] if 'geneName' in one]
    assert codons == sorted(codons, key=lambda one: (genes.index(one[0]), one[1], one[2]))


def test_fragments_of_one_gene_continue_the_positions(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A profile can split a gene. Its rows are sorted by position, not by fragment."""

    def load(name: str) -> dict:
        profile = load_profile(name)
        for one in profile['fragmentConfig']:
            if one.get('geneName') == 'IN':
                one['geneName'] = 'PR'
        return profile

    monkeypatch.setattr('tests.regression.common.load_profile', load)
    sam = SamBuilder('HIV1').add(4230, 4232).add(PR + 294, PR + 296)
    assert [row['position'] for row in count(sam, tmp_path) if row['gene'] == 'PR'] == ['99', '100']
