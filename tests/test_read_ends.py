"""Codons of reads that start or end next to an insertion.

post-align realigns such reads, its repository has the detailed tests.
"""

import csv
import io
from collections import Counter
from pathlib import Path

import pytest

from .regression.common import run_sam
from .regression.crafted_cases import SamBuilder, make_read

RT69 = 2550 + 69 * 3 - 1  # last base of RT 69


def count(sam: SamBuilder, tmp_path: Path) -> tuple[Counter[str], int]:
    rows = [
        row for row in csv.DictReader(io.StringIO(run_sam(sam.text, 'HIV1', str(tmp_path))[0]))
        if row['gene'] == 'RT' and row['position'] == '69'
    ]
    return Counter({row['codon']: int(row['count']) for row in rows}), int(rows[0]['total'])


def add_end(sam: SamBuilder, ref: str, inserted: str, copies: int) -> None:
    start = RT69 - 90
    for _ in range(copies):
        sam.raw(0, start, f'91M{len(inserted)}S', ref[start - 1:RT69] + inserted)


@pytest.mark.parametrize('wild_type', [0, 60, 120])
def test_frequency_of_an_insertion(wild_type: int, tmp_path: Path) -> None:
    """Read ends do not change the frequency much, however common the insertion is."""
    sam = SamBuilder('HIV1').add(RT69 - 90, RT69 + 90, (RT69, 'ins', 'AGTTCT'), copies=60)
    if wild_type:
        sam.add(RT69 - 90, RT69 + 90, copies=wild_type)
        sam.add(RT69 - 90, RT69 + 4, copies=wild_type // 6)
    ref = sam.ref
    add_end(sam, ref, 'AGTTCT' + ref[RT69:RT69 + 12], 10)
    add_end(sam, ref, 'AGTT', 10)
    codons, total = count(sam, tmp_path)
    codon = ref[RT69 - 3:RT69]
    # four bases show that a read has no insertion, but not all of the insertion
    without = wild_type + wild_type // 6
    assert total == 70 + without
    assert codons == Counter({f'{codon}AGTTCT': 70, codon: without})
    assert abs(70 / total - 80 / (80 + without)) < 0.04


def test_second_insertion_nearby(tmp_path: Path) -> None:
    """Reads that end or start next to two insertions get both of them."""
    second = RT69 + 24
    edits: list = [(RT69, 'ins', 'AGTTCT'), (second, 'ins', 'CCGCAC')]
    sam = SamBuilder('HIV1').add(RT69 - 90, RT69 + 90, *edits, copies=20)
    full, _ = make_read(sam.ref, RT69 - 90, RT69 + 90, edits)
    # 91 bases up to RT 69, 6 inserted, 24 between, 6 inserted, 66 after
    for _ in range(5):
        sam.raw(0, RT69 - 90, '91M54S', full[:145])
        sam.raw(0, second + 1, '54S66M', full[-120:])
    rows = list(csv.DictReader(io.StringIO(run_sam(sam.text, 'HIV1', str(tmp_path))[0])))
    counts = {
        int(row['position']): (len(row['codon']), int(row['count']))
        for row in rows if row['gene'] == 'RT' and 66 <= int(row['position']) <= 80
    }
    assert len(counts) == 15
    assert counts == {pos: (9 if pos in (69, 77) else 3, 30) for pos in counts}


def test_rare_insertions_are_left_alone(tmp_path: Path) -> None:
    sam = SamBuilder('HIV1').add(RT69 - 90, RT69 + 90, (RT69, 'ins', 'AGTTCT'), copies=2)
    sam.add(RT69 - 90, RT69 + 90, copies=98)
    add_end(sam, sam.ref, 'AGTT', 3)
    _, total = count(sam, tmp_path)
    assert total == 103
