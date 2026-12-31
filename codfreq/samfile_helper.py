import pysam  # type: ignore
import cython  # type: ignore
from typing import List, Tuple


@cython.ccall
@cython.inline
@cython.returns(list)
def chunked_samfile(
    samfile: str,
    chunk_size: int = 50000
) -> List[Tuple[int, int]]:
    """Find out positions in sam/bam file for given chunk_size"""
    return count_and_chunk_samfile(samfile, chunk_size)[1]


@cython.ccall
@cython.returns(tuple)
def count_and_chunk_samfile(
    samfile: str,
    chunk_size: int = 50000
) -> Tuple[int, List[Tuple[int, int]]]:
    """Find out number of reads and positions for given chunk_size"""

    num_reads: int = 0
    chunks: List[Tuple[int, int]] = []
    cur_chunk_size: int
    cur_begin: int
    cur_end: int

    with pysam.AlignmentFile(samfile, 'rb') as samfp:
        cur_begin = samfp.tell()
        cur_chunk_size = 0

        # find out chunk start and end
        for _ in samfp:
            num_reads += 1
            cur_chunk_size += 1
            if cur_chunk_size == chunk_size:
                cur_end = samfp.tell()
                chunks.append((cur_begin, cur_end))
                cur_begin = cur_end
                cur_chunk_size = 0
        cur_end = samfp.tell()
        if cur_end > cur_begin:
            chunks.append((cur_begin, cur_end))

    return num_reads, chunks
