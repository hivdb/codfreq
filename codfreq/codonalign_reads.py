"""Codon-align every read of a BAM file with post-align."""

import re
import subprocess
import sys

from .codfreq_types import (
    CodonAlignmentConfig,
    DerivedFragmentConfig,
    MainFragmentConfig,
    NAPos,
    NAPosRange
)

CODON_ALIGN_WINDOW_SIZE = 10
CODON_ALIGN_MIN_GAP_DISTANCE = 30


def split_config(
    config: CodonAlignmentConfig,
    refranges: list[NAPosRange]
) -> list[tuple[NAPos, NAPos, str]]:
    """Translate a codon alignment setting to positions of the main reference.

    :param config: setting of a gene, its positions count from the gene start
    :param refranges: ranges of the gene in the main reference
    :returns: start, end and gap placement scores for each range of the gene.
        They start and end with a complete codon.
    """
    results: list[tuple[NAPos, NAPos, str]] = []
    offset: int = 0  # number of gene positions before the current range
    for start, end in refranges:
        shift: int = start - offset - 1
        rel_start: NAPos = max(config.get('relRefStart', 1), offset + 1)
        rel_end: NAPos = min(
            config.get('relRefEnd', offset + end - start + 1),
            offset + end - start + 1
        )
        rel_start += (1 - rel_start) % 3
        rel_end -= rel_end % 3
        offset += end - start + 1
        if rel_start > rel_end:
            continue
        scores: list[str] = []
        for score in (config.get('relGapPlacementScore') or '').split(','):
            match = re.match(r'\d+', score)
            if match and rel_start <= int(match.group()) <= rel_end:
                scores.append(
                    f'{int(match.group()) + shift}{score[match.end():]}')
        results.append((
            rel_start + shift,
            rel_end + shift,
            ','.join(scores)
        ))
    return results


def get_postalign_command(
    refpath: str,
    fragment: DerivedFragmentConfig
) -> list[str]:
    """Create the post-align command that codon-aligns the reads of a gene."""
    command: list[str] = [
        sys.executable, '-m', 'postalign.entry', '--quiet',
        '-f', 'SAM', '-i', '-', '-o', '-', '-r', refpath
    ]
    for config in fragment.get('codonAlignment') or [{}]:
        for start, end, scores in split_config(config, fragment['refRanges']):
            command.extend([
                'codon-alignment',
                '--min-gap-distance',
                str(config.get('minGapDistance') or
                    CODON_ALIGN_MIN_GAP_DISTANCE),
                '--window-size',
                str(config.get('windowSize') or CODON_ALIGN_WINDOW_SIZE)
            ])
            if scores:
                command.extend(['--gap-placement-score', scores])
            command.extend([str(start), str(end)])
    # A read has sequencing errors: --keep-frameshifts prevents that an
    # inserted and a deleted base cancel out and create false mutations.
    # --compare-reads: aligned one by one, reads that start or end next to a
    # common insertion would count as reads without it.
    command.extend([
        'save-sam', '--keep-frameshifts', '--compare-reads', '--threads', '1'
    ])
    return command


def codonalign_reads(
    bamfile: str,
    output_bamfile: str,
    refpath: str,
    ref: MainFragmentConfig,
    fragment: DerivedFragmentConfig
) -> None:
    """Write the reads that overlap with a gene, codon-aligned for this gene.

    Genes can overlap in different reading frames, so each gene needs its own
    alignment of a read. The output is not sorted by position.

    :param bamfile: sorted and indexed BAM file
    :param refpath: FASTA file of the main reference
    """
    commands: list[list[str]] = [
        ['samtools', 'view', '-h', '-M', bamfile, *(
            f'{ref["fragmentName"]}:{start}-{end}'
            for start, end in fragment['refRanges']
        )],
        get_postalign_command(refpath, fragment),
        ['samtools', 'view', '-b', '-1', '-o', output_bamfile, '-']
    ]
    procs: list[subprocess.Popen[bytes]] = []
    for command in commands:
        stdin = procs[-1].stdout if procs else subprocess.DEVNULL
        procs.append(subprocess.Popen(
            command,
            stdin=stdin,
            stdout=None if command is commands[-1] else subprocess.PIPE
        ))
        if procs[1:] and procs[-2].stdout:
            # only the next program holds the pipe, so that a failure ends all
            procs[-2].stdout.close()
    for proc, returncode in [(proc, proc.wait()) for proc in procs]:
        if returncode:
            raise subprocess.CalledProcessError(returncode, proc.args)
