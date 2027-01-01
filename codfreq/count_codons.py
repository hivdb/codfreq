"""Count the codons of aligned reads with post-align."""

import csv
import os
import re
import subprocess
import sys
import tempfile
from collections.abc import Iterator
from concurrent.futures import ThreadPoolExecutor
from typing import TypedDict, cast

from tqdm import tqdm  # type: ignore

from .codfreq_types import (
    AAPos,
    CodFreqRow,
    CodonAlignmentConfig,
    DerivedFragmentConfig,
    FASTQFileName,
    Header,
    MainFragmentConfig,
    NAPos,
    NAPosRange,
    Profile,
    RegionalConsensus
)
from .filename_helper import name_bamfile
from .json_progress import JsonProgress

CODFREQ_HEADER: list[str] = [
    'gene', 'position',
    'total', 'codon', 'count',
    'total_quality_score'
]
CODON_ALIGN_WINDOW_SIZE = 10
CODON_ALIGN_MIN_GAP_DISTANCE = 30


class CodFreq(TypedDict):
    """Content of a CodFreq file."""
    rows: list[CodFreqRow]
    untranslated: list[RegionalConsensus]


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


def format_ranges(ranges: list[NAPosRange]) -> str:
    return ','.join(f'{start}-{end}' for start, end in ranges)


def get_gene_options(fragment: DerivedFragmentConfig) -> list[str]:
    """Create the post-align commands that count the codons of a gene."""
    options: list[str] = []
    configs = fragment.get('codonAlignment')
    # no codon alignment if explicitly defined codonAlignment=False
    for config in [] if configs is False else configs or [{}]:
        for start, end, scores in split_config(config, fragment['refRanges']):
            options.extend([
                'codon-alignment',
                '--min-gap-distance',
                str(config.get('minGapDistance') or
                    CODON_ALIGN_MIN_GAP_DISTANCE),
                '--window-size',
                str(config.get('windowSize') or CODON_ALIGN_WINDOW_SIZE)
            ])
            if scores:
                options.extend(['--gap-placement-score', scores])
            options.extend([str(start), str(end)])
    options.extend([
        'save-codfreq',
        '--gene',
        f'{fragment["geneName"]}:{format_ranges(fragment["refRanges"])}'
    ])
    if configs is not False:
        # A read has sequencing errors: --keep-frameshifts prevents that an
        # inserted and a deleted base cancel out and create false mutations.
        # --compare-reads: aligned one by one, reads that start or end next to
        # a common insertion would count as reads without it.
        options.extend(['--keep-frameshifts', '--compare-reads'])
    return options


def get_untranslated_options(regions: list[RegionalConsensus]) -> list[str]:
    """Create the post-align command for the consensus of regions."""
    options: list[str] = ['save-codfreq']
    for region in regions:
        options.extend([
            '--untranslated',
            f'{region["name"]}:{region["refStart"]}-{region["refEnd"]}'
        ])
    return options


def run_postalign(
    bamfile: str,
    refpath: str,
    locations: list[str],
    options: list[str]
) -> list[str]:
    """Send reads of a BAM file to post-align.

    :param bamfile: sorted and indexed BAM file
    :param refpath: FASTA file of the reference
    :param locations: only use the reads that overlap with these
    :param options: commands of post-align
    :returns: lines of the output
    """
    view = subprocess.Popen(
        ['samtools', 'view', '-h', '-M', bamfile, *locations],
        stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE)
    postalign = subprocess.Popen(
        [sys.executable, '-m', 'postalign.entry', '--quiet', '-f', 'SAM',
         '-i', '-', '-o', '-', '-r', refpath, *options, '--threads', '1'],
        stdin=view.stdout,
        stdout=subprocess.PIPE,
        text=True)
    if view.stdout:
        # only post-align holds the pipe, so that a failure ends both
        view.stdout.close()
    output, _ = postalign.communicate()
    view.wait()
    for proc in (view, postalign):
        if proc.returncode:
            raise subprocess.CalledProcessError(proc.returncode, proc.args)
    return output.splitlines()


def read_untranslated(lines: list[str]) -> Iterator[RegionalConsensus]:
    """Read the regions at the top of a CodFreq file."""
    for line in lines:
        match = re.fullmatch(r'# (.+) (\d+)\.\.(\d+): (\S+)', line)
        if match:
            name, start, end, consensus = match.groups()
            yield {
                'name': name,
                'refStart': int(start),
                'refEnd': int(end),
                'consensus': consensus
            }


def count_reference(
    bamfile: str,
    ref: MainFragmentConfig,
    fragments: list[DerivedFragmentConfig],
    offsets: dict[Header, AAPos],
    regions: list[RegionalConsensus],
    workers: int,
    log_format: str,
    fnpair: tuple[FASTQFileName | None, ...]
) -> CodFreq:
    """Count the reads that are aligned to a reference.

    Genes can overlap in different reading frames, so each gene needs its own
    alignment of a read.

    :param offsets: number of codons of a gene before each fragment
    """
    pbar: JsonProgress | tqdm
    refname = ref['fragmentName']
    result: CodFreq = {'rows': [], 'untranslated': []}
    if log_format == 'json':
        pbar = JsonProgress(
            total=len(fragments), description=bamfile, fastqs=fnpair)
    else:
        pbar = tqdm(total=len(fragments))
        pbar.set_description(f'Processing {bamfile}')
    with (
        tempfile.TemporaryDirectory(prefix='codfreq') as tmpdir,
        ThreadPoolExecutor(workers) as executor
    ):
        refpath = os.path.join(tmpdir, 'ref.fas')
        with open(refpath, 'w') as fp:
            fp.write(f'>{refname}\n{ref["refSequence"]}\n')
        genes = [
            executor.submit(
                run_postalign, bamfile, refpath,
                [f'{refname}:{start}-{end}'
                 for start, end in fragment['refRanges']],
                get_gene_options(fragment)
            )
            for fragment in fragments
        ]
        if regions:
            untranslated = executor.submit(
                run_postalign, bamfile, refpath,
                [f'{refname}:{region["refStart"]}-{region["refEnd"]}'
                 for region in regions],
                get_untranslated_options(regions)
            )
        for fragment, gene in zip(fragments, genes):
            offset = offsets[fragment['fragmentName']]
            for row in csv.DictReader(gene.result()):
                result['rows'].append({
                    'gene': row['gene'],
                    'position': int(row['position']) + offset,
                    'total': int(row['total']),
                    'codon': row['codon'],
                    'count': int(row['count']),
                    'total_quality_score': int(row['total_quality_score'])
                })
            pbar.update(1)
        if regions:
            result['untranslated'].extend(
                read_untranslated(untranslated.result()))
    pbar.close()
    return result


def get_fragments(
    profile: Profile,
    refname: str
) -> list[DerivedFragmentConfig]:
    """Find the genes of a reference."""
    fragments: list[DerivedFragmentConfig] = []
    for config in profile['fragmentConfig']:
        if config.get('fromFragment') == refname and config.get('geneName'):
            fragments.append(cast(DerivedFragmentConfig, config))
    return fragments


def get_offsets(profile: Profile) -> dict[Header, AAPos]:
    """Find out where the fragments start in their genes.

    If a gene has several fragments, their positions continue.
    """
    offsets: dict[Header, AAPos] = {}
    gene_sizes: dict[str, AAPos] = {}
    for config in profile['fragmentConfig']:
        gene = config.get('geneName')
        if isinstance(gene, str):
            fragment = cast(DerivedFragmentConfig, config)
            offset = gene_sizes.get(gene, 0)
            offsets[config['fragmentName']] = offset
            gene_sizes[gene] = offset + sum(
                end - start + 1 for start, end in fragment['refRanges']) // 3
    return offsets


def get_regions(profile: Profile, refname: str) -> list[RegionalConsensus]:
    """Find the regions of a reference that are not in the table of codons."""
    regions: list[RegionalConsensus] = []
    for region in profile['sequenceAssemblyConfig']:
        name = region.get('name')
        start = region.get('refStart')
        end = region.get('refEnd')
        if region.get('fromFragment') != refname or name is None:
            continue
        if start is not None and end is not None:
            regions.append({
                'name': name,
                'refStart': start,
                'refEnd': end,
                'consensus': ''
            })
    return regions


def count_codons(
    name: str,
    fnpair: tuple[FASTQFileName | None, ...],
    profile: Profile,
    workers: int,
    log_format: str = 'text'
) -> CodFreq:
    """Count the codons in the BAM files of a sample.

    :param name: path of the sample, without extension
    :param fnpair: FASTQ files of the sample, for the progress messages
    :param workers: how many genes are processed at the same time
    :param log_format: 'json' or 'text'
    """
    result: CodFreq = {'rows': [], 'untranslated': []}
    for config in profile['fragmentConfig']:
        if not config.get('refSequence'):
            continue
        refname = config['fragmentName']
        part = count_reference(
            name_bamfile(name, refname, is_trimmed=True),
            cast(MainFragmentConfig, config),
            get_fragments(profile, refname),
            get_offsets(profile),
            get_regions(profile, refname),
            workers,
            log_format,
            fnpair)
        result['rows'].extend(part['rows'])
        result['untranslated'].extend(part['untranslated'])
    genes = [config.get('geneName') for config in profile['fragmentConfig']]
    result['rows'].sort(key=lambda row: genes.index(row['gene']))
    return result
