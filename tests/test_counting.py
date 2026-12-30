"""Properties that the codon counts must have, whatever the alignment method is."""

import csv
import io
import tracemalloc
from array import array
from collections import defaultdict
from pathlib import Path

import pysam  # type: ignore
import pytest

from codfreq.posnas import iter_single_read_posnas
from codfreq.sam2codfreq import sam2codfreq
from codfreq.sam2consensus import sam2consensus
from codfreq.samfile_helper import chunked_samfile

from .regression.common import READ_SETS, load_profile, load_xz, main_reference, run_sam
from .regression.crafted_cases import SamBuilder

PR = 2253


def read_rows(codfreq: str) -> list[dict[str, str]]:
    return list(csv.DictReader(io.StringIO(codfreq)))


def count(sam: SamBuilder, tmp_path: Path, **options: int) -> list[dict[str, str]]:
    return read_rows(run_sam(sam.text, sam.profile, str(tmp_path), **options)[0])


def test_posnas_with_gaps() -> None:
    #        ref 1 2 - 3 4 5
    #       read A C G T - A
    pairs = [(0, 0), (1, 1), (2, None), (3, 2), (None, 3), (4, 4)]
    posnas = iter_single_read_posnas('ACGTA', array('B', [10, 11, 12, 13, 14]), pairs)
    assert posnas == [
        (1, 0, ord('A'), 10),
        (2, 0, ord('C'), 11),
        (2, 1, ord('G'), 12),
        (3, 0, ord('T'), 13),
        (4, 0, ord('-'), 13),  # a deletion has the quality of the base before it
        (5, 0, ord('A'), 14),
    ]


def test_posnas_drop_insertions_at_the_ends() -> None:
    pairs = [(0, None), (1, 0), (2, 1), (3, None)]
    posnas = iter_single_read_posnas('ACGT', None, pairs)
    assert posnas == [(1, 0, ord('C'), 1), (2, 0, ord('G'), 1)]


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


def test_quality_cutoff(tmp_path: Path) -> None:
    sam = SamBuilder('HIV1').add(PR, PR + 2, copies=2).add(PR, PR + 2, quality='+')
    assert {row['total'] for row in count(sam, tmp_path, site_quality_cutoff=20)} == {'2'}
    assert {row['total'] for row in count(sam, tmp_path)} == {'3'}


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


@pytest.mark.parametrize('chunk_size', [1, 7, 1000])
def test_chunks_hold_every_read_once(chunk_size: int, tmp_path: Path) -> None:
    sam = load_xz('hiv1_ls454_junior.sam.xz')
    (tmp_path / 'in.sam').write_text(sam)
    bam = str(tmp_path / 'in.bam')
    pysam.sort('-o', bam, str(tmp_path / 'in.sam'))
    names = []
    with pysam.AlignmentFile(bam) as fp:
        for start, end in chunked_samfile(bam, chunk_size):
            fp.seek(start)
            for read in fp:
                if fp.tell() > end:
                    break
                names.append(read.query_name)
    assert sorted(names, key=int) == [str(i + 1) for i in range(len(names))]
    assert len(names) == sum(not line.startswith('@') for line in sam.splitlines())


def test_chunk_size_does_not_change_the_counts(tmp_path: Path) -> None:
    profile = load_profile('HIV1')
    refname, refseq = main_reference(profile)
    fragments = [
        {**one, 'refRanges': [(start, end) for start, end in one['refRanges']]}
        for one in profile['fragmentConfig']
        if 'fromFragment' in one
    ]
    run_sam(load_xz('hiv1_ls454_junior.sam.xz'), 'HIV1', str(tmp_path))
    ref = {'fragmentName': refname, 'refSequence': refseq}
    bam = str(tmp_path / f'reads.{refname}.bam')
    first, *others = [
        sam2codfreq(bam, ref, fragments, workers=2, log_format='json', chunk_size=size)  # type: ignore[arg-type]
        for size in (13, 100, 25000)
    ]
    assert others == [first, first]


def test_memory_of_the_consensus(tmp_path: Path) -> None:
    """With all reads in memory, 22,000 long reads needed more than 12 GB"""
    path = str(tmp_path / 'a.bam')
    size, num_reads = 2_000, 200
    header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': 'ref', 'LN': size}]}
    with pysam.AlignmentFile(path, 'wb', header=header) as bam:
        for index in range(num_reads):
            read = pysam.AlignedSegment(bam.header)
            read.query_name = f'read{index}'
            read.query_sequence = 'ACGT' * (size // 4)
            read.query_qualities = pysam.qualitystring_to_array('I' * size)
            read.reference_id = read.reference_start = 0
            read.cigarstring = f'{size}M'
            bam.write(read)
    pysam.index(path)
    tracemalloc.start()
    region = sam2consensus(path, {'name': 'a', 'fromFragment': 'ref', 'refStart': 3, 'refEnd': size})
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    assert region['consensus'] == 'GT' + 'ACGT' * (size // 4 - 1)
    assert peak < 5_000_000
