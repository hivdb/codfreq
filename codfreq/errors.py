"""Errors that a user can understand and solve."""

import gzip
import os
import re
import zlib
from typing import IO, Iterator, Optional, cast

import click  # type: ignore

TRY_AGAIN = 'the file is probably incomplete, copy or upload it again'

# lines in the report of fastp, what they mean, and what the user can do
FILTERS = [
    ('reads failed due to low quality', 'low quality',
     'turn off quality filtering if the quality scores are missing '
     'or if low scores are normal for the sequencer'),
    ('reads failed due to too many N', 'too many N', None),
    ('reads failed due to too short', 'too short',
     'check the adapter sequence and the minimum length'),
    ('reads failed due to too long', 'too long', 'check the maximum length')
]


class CodFreqError(click.ClickException):  # type: ignore
    """The message is shown to the user, without a traceback."""


class CommandError(CodFreqError):
    """A program that codfreq calls has failed.

    :param program: name of the program
    :param output: what it wrote to stderr
    """

    def __init__(self, program: str, output: str) -> None:
        lines = [
            ''.join(char for char in line if char.isprintable()).strip()
            for line in output.splitlines()
        ]
        lines = [line for line in lines if line]
        errors = [line for line in lines if 'error' in line.lower()]
        reason = (errors or lines or ['no message'])[-1]
        super().__init__('{} failed: {}'.format(program, reason[:300]))


def open_fastq(path: str) -> IO[bytes]:
    """Open a FASTQ file like fastp does: the name tells if it is compressed.

    :param path: path of the file
    :returns: the uncompressed file
    """
    if path.lower().endswith('.gz'):
        return cast(IO[bytes], gzip.open(path, 'rb'))
    return open(path, 'rb')


def find_fastq_problem(path: str) -> tuple[int, Optional[str]]:
    """Look for the first damaged read of a FASTQ file.

    :param path: path of the file
    :returns: number of good reads before it, and what is wrong or ``None``
    """
    count = 0
    try:
        with open_fastq(path) as fp:
            for header, seq, plus, qual in iter_records(fp):
                problem = check_record(header, seq, plus, qual)
                if problem:
                    return count, 'read {:,} {}'.format(count + 1, problem)
                count += 1
    except gzip.BadGzipFile:
        return count, 'the file is not a valid gzip file'
    except EOFError:
        return count, 'the compressed file ends too early, ' + TRY_AGAIN
    except zlib.error:
        return count, 'the compressed data are damaged, ' + TRY_AGAIN
    return count, None


def iter_records(fp: IO[bytes]) -> Iterator[tuple[bytes, ...]]:
    """Yield the four lines of each read; missing lines are empty.

    :param fp: a FASTQ file
    """
    lines = (line.rstrip(b'\r\n') for line in fp)
    # empty lines between the reads and at the end are no problem for fastp
    for header in lines:
        if header:
            yield (header, *(next(lines, b'') for _ in range(3)))


def check_record(
    header: bytes,
    seq: bytes,
    plus: bytes,
    qual: bytes
) -> Optional[str]:
    """Return what is wrong with the four lines of a read, or ``None``.

    :param header: line that starts with ``@``
    :param seq: line with the bases
    :param plus: line that starts with ``+``
    :param qual: line with the quality scores
    """
    if b'\0' in header + seq + plus + qual:
        return 'contains empty (NUL) bytes, ' + TRY_AGAIN
    if not header.startswith(b'@'):
        return ('does not start with "@", '
                'this is not a FASTQ file or a line is missing')
    if not plus:
        return 'ends too early, ' + TRY_AGAIN
    if not plus.startswith(b'+'):
        return 'has no "+" in its third line'
    if len(seq) != len(qual):
        return 'has {:,} bases but {:,} quality scores, {}'.format(
            len(seq), len(qual), TRY_AGAIN)
    return None


def explain_fastp_error(
    error: CommandError,
    *paths: Optional[str]
) -> CodFreqError:
    """Find out why fastp could not read the FASTQ files.

    :param error: the error of fastp, returned if the files look good
    :param paths: one or two FASTQ files
    :returns: an error that names the file and the read
    """
    files = [path for path in paths if path]
    results = [find_fastq_problem(path) for path in files]
    problems = [
        '{}: {}'.format(os.path.basename(path), problem)
        for path, (_, problem) in zip(files, results) if problem
    ]
    if problems:
        return CodFreqError('Damaged FASTQ file. ' + '; '.join(problems) + '.')
    if len({count for count, _ in results}) > 1:
        return CodFreqError((
            'The paired FASTQ files have different '
            'numbers of reads: {}.'
        ).format(
            ', '.join(
                '{} has {:,}'.format(os.path.basename(path), count)
                for path, (count, _) in zip(files, results)
            )
        ))
    return error


def explain_no_reads(name: str, path: str, report: str) -> Optional[str]:
    """Find out why fastp has left no reads.

    :param name: name of the sample
    :param path: the gzip file written by fastp
    :param report: what fastp wrote to stderr
    :returns: the reason, or ``None`` if there are reads
    """
    with gzip.open(path, 'rb') as fp:
        if fp.read(1):
            return None

    def count(label: str) -> int:
        match = re.search(r'^{}: (\d+)'.format(label), report, re.M)
        return int(match.group(1)) if match else 0

    total = count('reads passed filter')
    if total:
        # only the merged reads are written unless the others are wanted too
        return ('{}: no reads are left because no read pairs overlap, '
                'include the unmerged reads.').format(name)
    reasons = [
        (count(label), reason, advice) for label, reason, advice in FILTERS]
    reasons = sorted(
        (row for row in reasons if row[0]), key=lambda row: -row[0])
    if not reasons:
        return '{}: the FASTQ file has no reads.'.format(name)
    message = '{}: no reads are left after filtering ({})'.format(
        name, ', '.join(
            '{:,} {}'.format(num, reason) for num, reason, _ in reasons))
    advice = reasons[0][2]
    return message + ('; {}.'.format(advice) if advice else '.')
