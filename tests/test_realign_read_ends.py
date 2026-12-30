"""Reads that start or end next to an insertion.

The alignments are written by hand, as minimap2 reports them.
"""

import csv
import io
from collections import Counter
from pathlib import Path

import pytest

from codfreq.realign_read_ends import find_common_insertions, get_codon_ends, realign_cigar, realign_tail

from .regression.common import run_sam
from .regression.crafted_cases import SamBuilder

M, I, D, S, H = 0, 1, 2, 4, 5  # noqa: E741

LEFT = 'GCTTGCAACGTAGACTCA'
CODON = 'TCT'
RIGHT = 'AAATGGAGAAAATTAGTC'
REF = LEFT + CODON + RIGHT
POS = len(LEFT + CODON)
INS = 'AGTGCC'

RT69 = 2550 + 69 * 3 - 1  # last base of RT 69


def realign(cigar: list[tuple[int, int]], start: int, query: str) -> tuple[int, list[tuple[int, int]]] | None:
    return realign_cigar(cigar, start, query, REF, POS, [INS])


def test_clipped_end() -> None:
    query = LEFT + CODON + INS + RIGHT[:9]
    assert realign([(M, POS), (S, 15)], 0, query) == (0, [(M, POS), (I, 6), (M, 9)])


def test_clipped_start() -> None:
    query = LEFT[-6:] + CODON + INS + RIGHT
    # the inserted bases are at the position of codon 7 and 6
    assert realign([(S, 9), (M, 24)], POS - 6, query) == (POS - 9, [(M, 9), (I, 6), (M, 18)])


def test_insertion_aligned_as_mismatches() -> None:
    query = LEFT + CODON + INS + RIGHT[:3]
    assert realign([(H, 5), (M, POS + 9), (H, 7)], 0, query) == (
        0,
        [(H, 5), (M, POS), (I, 6), (M, 3), (H, 7)],
    )


def test_bases_after_the_match_stay_clipped() -> None:
    query = LEFT + CODON + INS + RIGHT[:9] + 'CCCCCCC'
    assert realign([(M, POS), (S, 22)], 0, query) == (0, [(M, POS), (I, 6), (M, 9), (S, 7)])


@pytest.mark.parametrize('size', range(9))
def test_too_short_to_know(size: int) -> None:
    """The codon before the insertion is not counted, with and without the insertion."""
    for tail in (INS + RIGHT, RIGHT):
        query = LEFT + CODON + tail[:size]
        cigar = [(M, POS)] + ([(S, size)] if size else [])
        assert realign(cigar, 0, query) == (0, [(M, POS - 3), (S, 3 + size)])
    for head in (LEFT + CODON + INS, LEFT + CODON):
        if size >= 3:
            query = head[len(head) - size:] + RIGHT
            cigar = [(S, size - 3), (M, 3 + len(RIGHT))] if size > 3 else [(M, 3 + len(RIGHT))]
            assert realign(cigar, POS - 3, query) == (POS, [(S, size), (M, len(RIGHT))])


def test_reads_without_the_insertion_do_not_change() -> None:
    assert realign([(M, len(REF))], 0, REF) is None
    assert realign([(M, POS + 9)], 0, REF[:POS + 9]) is None
    # a mutation
    query = LEFT + CODON + 'C' + RIGHT[1:]
    assert realign([(M, len(REF))], 0, query) is None
    # something else is clipped
    assert realign([(M, POS), (S, 12)], 0, LEFT + CODON + 'CTCTCTTATACA') is None


def test_other_gaps_do_not_change() -> None:
    query = LEFT + CODON + INS + RIGHT
    assert realign([(M, POS), (I, 6), (M, len(RIGHT))], 0, query) is None
    assert realign([(M, POS + 2), (D, 1), (M, 15)], 0, REF[:POS + 2] + REF[POS + 3:]) is None


def test_most_similar_insertion() -> None:
    assert realign_tail('AGTACC' + RIGHT, RIGHT, [INS, 'AGTACC', 'AGT']) == (6, 18)
    assert realign_tail('AGT' + RIGHT, RIGHT, [INS, 'AGTACC', 'AGT']) == (3, 18)


def test_codon_ends() -> None:
    assert get_codon_ends([(11, 19)]) == {13, 16, 19}
    # codon 2 is split
    assert get_codon_ends([(11, 14), (101, 105)]) >= {13, 105}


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
    assert total == 70 + wild_type
    assert codons == Counter({f'{codon}AGTTCT': 70, codon: wild_type})


def test_rare_insertions_are_left_alone(tmp_path: Path) -> None:
    sam = SamBuilder('HIV1').add(RT69 - 90, RT69 + 90, (RT69, 'ins', 'AGTTCT'), copies=2)
    sam.add(RT69 - 90, RT69 + 90, copies=98)
    add_end(sam, sam.ref, 'AGTT', 3)
    _, total = count(sam, tmp_path)
    assert total == 103


def test_deleted_codons_are_not_insertions(tmp_path: Path) -> None:
    import pysam  # type: ignore

    sam = SamBuilder('HIV1').add(RT69 - 90, RT69 + 90, (RT69 + 1, 'del', 6), (RT69 + 40, 'ins', 'A'), copies=9)
    (tmp_path / 'x.sam').write_text(sam.text)
    pysam.sort('-o', str(tmp_path / 'x.bam'), str(tmp_path / 'x.sam'))
    assert find_common_insertions(str(tmp_path / 'x.bam'), get_codon_ends([(2550, 4229)])) == {}
