"""Realign reads that start or end next to a common insertion.

The aligner cannot place an insertion close to the end of a read. It clips
the inserted bases or aligns them as mismatches, so the read is counted as one
without the insertion. If other reads show the insertion, such ends can be
compared with it.
"""

import os
from collections import Counter

import cython  # type: ignore
import pysam  # type: ignore

from .codfreq_types import NAPos, NAPosRange

# An insertion is common if this part of the reads has it
MIN_INSERTION_FREQ = 0.05
# Number of bases that a read must have beyond the insertion
MIN_ANCHOR = 3
# Number of bases beyond the insertion to compare
MAX_ANCHOR = 12
# The insertion must save this number of mismatches
MIN_IMPROVEMENT = 2

BAM_CMATCH = 0
BAM_CINS = 1
BAM_CSOFT_CLIP = 4
BAM_CHARD_CLIP = 5
CONSUMES_QUERY = (0, 1, 4, 7, 8)
CONSUMES_REF = (0, 2, 3, 7, 8)

CigarTuples = list[tuple[int, int]]


def get_codon_ends(refranges: list[NAPosRange]) -> set[NAPos]:
    """Return the last positions of all codons of a gene."""
    ends: set[NAPos] = set()
    offset: int = 0
    for start, end in refranges:
        first: NAPos = start + (2 - offset) % 3
        ends.update(range(first, end + 1, 3))
        offset += end - start + 1
    return ends


def find_common_insertions(
    bamfile: str,
    codon_ends: set[NAPos]
) -> dict[NAPos, list[str]]:
    """Find insertions of whole codons which many reads have.

    :param codon_ends: only insertions after these positions are searched
    :returns: inserted sequences by the position before the insertion
    """
    pos: cython.int
    qpos: cython.int
    op: cython.int
    size: cython.int
    insertions: dict[NAPos, Counter[str]] = {}
    starts: Counter[NAPos] = Counter()
    ends: Counter[NAPos] = Counter()

    with pysam.AlignmentFile(bamfile, 'rb') as samfp:
        for read in samfp:
            if not read.cigartuples or not read.query_sequence:
                continue
            pos = read.reference_start
            qpos = 0
            starts[pos + 1] += 1
            for op, size in read.cigartuples:
                if op == BAM_CINS and size % 3 == 0 and pos in codon_ends:
                    insertions.setdefault(pos, Counter())[
                        read.query_sequence[qpos:qpos + size]
                    ] += 1
                if op in CONSUMES_QUERY:
                    qpos += size
                if op in CONSUMES_REF:
                    pos += size
            ends[pos] += 1

    results: dict[NAPos, list[str]] = {}
    for inspos, seqs in insertions.items():
        # reads with a base on both sides of the insertion
        depth: int = (
            sum(n for start, n in starts.items() if start <= inspos) -
            sum(n for end, n in ends.items() if end <= inspos)
        )
        min_reads: float = max(2, depth * MIN_INSERTION_FREQ)
        if sum(seqs.values()) >= min_reads:
            common = [
                seq for seq, n in seqs.most_common(5)
                if n >= min_reads / 5
            ]
            if common:
                results[inspos] = common
    return results


def count_mismatches(seq: str, other: str) -> int:
    count: cython.int = 0
    for a, b in zip(seq, other):
        if a != b:
            count += 1
    return int(count)


def matching_prefix(seq: str, refseq: str) -> int:
    """Return how many bases to align, the other ones are clipped."""
    score: cython.int = 0
    best_score: cython.int = 0
    best_size: cython.int = 0
    size: cython.int = 0
    for a, b in zip(seq, refseq):
        size += 1
        score += 1 if a == b else -2  # the same ratio as minimap2
        if score > best_score:
            best_score = score
            best_size = size
        elif score < best_score - 12:
            break
    return int(best_size)


def realign_tail(
    tail: str,
    refseq: str,
    insertions: list[str]
) -> tuple[int, int] | None:
    """Compare the end of a read with the reference and with insertions.

    :param tail: bases of the read after the insertion position
    :param refseq: bases of the reference after the insertion position
    :param insertions: inserted sequences that other reads have
    :returns: None if the read does not have an insertion, otherwise the size
        of the insertion and the number of bases to align after it. The size
        is 0 if the read is too short to know.
    """
    max_size: int = max(map(len, insertions))
    if len(tail) < max_size + MIN_ANCHOR:
        return 0, 0
    tail_start: str = tail[:max_size + MAX_ANCHOR]
    mismatches, _, inserted = min(
        (count_mismatches(tail_start, seq + refseq), idx, seq)
        for idx, seq in enumerate(insertions)
    )
    if (
        mismatches > len(tail_start) // 4 or
        mismatches + MIN_IMPROVEMENT > count_mismatches(tail_start, refseq)
    ):
        return None
    aligned: int = matching_prefix(tail[len(inserted):], refseq)
    if aligned < MIN_ANCHOR:
        return 0, 0
    return len(inserted), aligned


def realign_cigar(
    cigar: CigarTuples,
    start: int,
    query: str,
    refseq: str,
    pos: int,
    insertions: list[str]
) -> tuple[int, CigarTuples] | None:
    """Realign the ends of a read at the position of an insertion.

    :param cigar: CIGAR of the read
    :param start: number of reference bases before the alignment
    :param pos: number of reference bases before the insertion
    :returns: new start and CIGAR, None if they do not change
    """
    idx: int
    op: int
    size: int
    qpos: int = 0
    refpos: int = start
    for idx, (op, size) in enumerate(cigar):
        if op == BAM_CMATCH and refpos <= pos - 3 and refpos + size >= pos:
            # the read has the complete codon before the insertion
            break
        if op in CONSUMES_QUERY:
            qpos += size
        if op in CONSUMES_REF:
            refpos += size
    else:
        return None
    before: CigarTuples = cigar[:idx]
    after: CigarTuples = cigar[idx + 1:]
    left: int = pos - refpos  # aligned bases before the insertion
    right: int = size - left  # and after it
    split: int = qpos + left
    hard_before: CigarTuples = [
        one for one in before if one[0] == BAM_CHARD_CLIP]
    hard_after: CigarTuples = [
        one for one in after if one[0] == BAM_CHARD_CLIP]
    rest: int

    if all(op in (BAM_CSOFT_CLIP, BAM_CHARD_CLIP) for op, _ in after):
        result = realign_tail(
            query[split:],
            refseq[pos:pos + len(query)],
            insertions
        )
        if result:
            inserted, aligned = result
            if inserted:
                rest = len(query) - split - inserted - aligned
                return start, before + [
                    (BAM_CMATCH, left),
                    (BAM_CINS, inserted),
                    (BAM_CMATCH, aligned)
                ] + ([(BAM_CSOFT_CLIP, rest)] if rest else []) + hard_after
            # Do not count the codon before the insertion
            if left > 3:
                return start, before + [
                    (BAM_CMATCH, left - 3),
                    (BAM_CSOFT_CLIP, len(query) - split + 3)
                ] + hard_after
            return None

    if right and all(
        op in (BAM_CSOFT_CLIP, BAM_CHARD_CLIP) for op, _ in before
    ):
        result = realign_tail(
            query[:split][::-1],
            refseq[max(pos - len(query), 0):pos][::-1],
            [seq[::-1] for seq in insertions]
        )
        if result:
            inserted, aligned = result
            rest = split - inserted - aligned
            if inserted:
                return pos - aligned, hard_before + (
                    [(BAM_CSOFT_CLIP, rest)] if rest else []
                ) + [
                    (BAM_CMATCH, aligned),
                    (BAM_CINS, inserted),
                    (BAM_CMATCH, right)
                ] + after
            return pos, hard_before + [
                (BAM_CSOFT_CLIP, split),
                (BAM_CMATCH, right)
            ] + after
    return None


def realign_read_ends(
    bamfile: str,
    refseq: str,
    refranges: list[NAPosRange]
) -> None:
    """Realign the read ends next to common insertions, in place.

    Reads that are too short to show a common insertion no longer cover the
    codon before it, so that they are not counted as reads without it.

    :param bamfile: BAM file, codon-aligned for the gene
    :param refseq: sequence of the main reference
    :param refranges: ranges of the gene in the main reference
    """
    insertions = find_common_insertions(bamfile, get_codon_ends(refranges))
    if not insertions:
        return
    refseq = refseq.upper()
    output: str = bamfile + '.tmp'
    with (
        pysam.AlignmentFile(bamfile, 'rb') as samfp,
        pysam.AlignmentFile(
            output, 'wb', template=samfp, format_options=['level=1']
        ) as outfp
    ):
        for read in samfp:
            if read.cigartuples and read.query_sequence:
                end: int = read.reference_end or 0
                for pos, seqs in insertions.items():
                    if not read.reference_start < pos <= end:
                        continue
                    result = realign_cigar(
                        read.cigartuples,
                        read.reference_start,
                        read.query_sequence,
                        refseq,
                        pos,
                        seqs
                    )
                    if result:
                        read.reference_start, read.cigartuples = result
            outfp.write(read)
    os.replace(output, bamfile)
