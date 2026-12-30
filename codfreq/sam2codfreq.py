import os
import tempfile
import cython  # type: ignore
from tqdm import tqdm  # type: ignore
from collections import Counter
from more_itertools import unique_everseen

from typing import (
    Tuple,
    List,
    Dict,
    Optional,
    Any,
    Union,
    Literal,
    Counter as tCounter
)
from concurrent.futures import (
    Future,
    ProcessPoolExecutor,
    ThreadPoolExecutor
)

from .codfreq_types import (
    Header,
    AAPos,
    NAPosRange,
    Profile,
    GeneText,
    CodFreqRow,
    CodonText,
    FragmentInterval,
    FASTQFileName,
    FragmentConfig,
    MainFragmentConfig,
    CodonAlignmentConfig,
    DerivedFragmentConfig
)
from .sam2codfreq_types import (
    CodonCounter,
    CodonCounterByFragPos,
    TypedRefFragment,
    FragmentGeneLookup
)
from .samfile_helper import count_and_chunk_samfile
from .json_progress import JsonProgress
from .poscodons import iter_poscodons, PosCodon
from .codonalign_consensus import codonalign_consensus
from .codonalign_reads import codonalign_reads
from .realign_read_ends import realign_read_ends
from .filename_helper import name_bamfile


CODFREQ_HEADER: List[str] = [
    'gene', 'position',
    'total', 'codon', 'count',
    'total_quality_score'
]

ENCODING: str = 'UTF-8'


@cython.cfunc
@cython.inline
@cython.returns(list)
def build_fragment_intervals(
    fragments: List[DerivedFragmentConfig]
) -> List[FragmentInterval]:
    return [(
        fragment['refRanges'],
        fragment['fragmentName']
    ) for fragment in fragments]


@cython.cfunc
@cython.inline
@cython.returns(list)
def get_ref_ranges(config: Dict) -> List[NAPosRange]:
    refstart = config.get('refStart')
    refend = config.get('refEnd')
    orig_refranges = config.get('refRanges')
    refranges: List[NAPosRange] = []
    if isinstance(orig_refranges, list):
        refranges = [(start, end) for start, end in orig_refranges]
    elif isinstance(refstart, int) and isinstance(refend, int):
        refranges = [(refstart, refend)]
    return refranges


@cython.cfunc
@cython.inline
@cython.returns(tuple)
def get_ref_fragments(
    profile: Profile
) -> Tuple[
    List[Tuple[
        Header,
        MainFragmentConfig,
        List[DerivedFragmentConfig]
    ]],
    FragmentGeneLookup
]:
    refname: str
    codon_alignment: Optional[Union[
        Literal[False],
        List[CodonAlignmentConfig]
    ]]
    cda: CodonAlignmentConfig
    config: FragmentConfig
    ref_fragments: Dict[Header, TypedRefFragment] = {}
    frag_size_lookup: Dict[Header, AAPos] = {}
    for config in profile['fragmentConfig']:
        refname = config['fragmentName']
        refseq = config.get('refSequence')
        if isinstance(refseq, str):
            ref_fragments[refname] = {
                'ref': {
                    'fragmentName': refname,
                    'refSequence': refseq
                },
                'fragments': []
            }
    for config in profile['fragmentConfig']:
        refname = config['fragmentName']
        fromref = config.get('fromFragment')
        gene = config.get('geneName')
        refranges = get_ref_ranges(config)
        codon_alignment_raw: Any = config.get('codonAlignment')
        codon_alignment = None
        if isinstance(codon_alignment_raw, list):
            codon_alignment = []
            for one in codon_alignment_raw:
                cda = {}
                if 'relRefStart' in one:
                    cda['relRefStart'] = one['relRefStart']
                if 'relRefEnd' in one:
                    cda['relRefEnd'] = one['relRefEnd']
                if 'windowSize' in one:
                    cda['windowSize'] = one['windowSize']
                if 'minGapDistance' in one:
                    cda['minGapDistance'] = one['minGapDistance']
                if 'relGapPlacementScore' in one:
                    cda['relGapPlacementScore'] = one['relGapPlacementScore']
                codon_alignment.append(cda)
        elif codon_alignment_raw is False:
            codon_alignment = False

        if (
            isinstance(fromref, str) and
            (gene is None or isinstance(gene, str)) and
            refranges
        ):
            ref_fragments[fromref]['fragments'].append({
                'fragmentName': refname,
                'fromFragment': fromref,
                'geneName': gene,
                'refRanges': refranges,
                'codonAlignment': codon_alignment
            })
            frag_size_lookup[refname] = sum(
                (end - start + 1) for start, end in refranges
            ) // 3

    # build frag_gene_lookup
    gene_offsets: Dict[GeneText, AAPos] = {}
    frag_gene_lookup: FragmentGeneLookup = {}
    for config in profile['fragmentConfig']:
        refname = config['fragmentName']
        gene = config.get('geneName')

        if not isinstance(gene, str):
            continue

        if gene not in gene_offsets:
            gene_offsets[gene] = 0

        if refname not in frag_gene_lookup:
            frag_gene_lookup[refname] = []

        frag_gene_lookup[refname].append((gene, gene_offsets[gene]))
        gene_offsets[gene] += frag_size_lookup[refname]

    return [
        (refname, pair['ref'], pair['fragments'])
        for refname, pair in ref_fragments.items()
    ], frag_gene_lookup


@cython.cfunc
@cython.inline
@cython.returns(dict)
def to_codon_counter_by_fragpos(
    codon_counter: CodonCounter
) -> CodonCounterByFragPos:
    fragment_name: Header
    refpos: AAPos
    codons: tCounter[CodonText]
    codon: CodonText
    reformed: Dict[
        Tuple[Header, AAPos],
        Counter[CodonText]
    ] = {}

    for (fragment_name, refpos, codon), count in codon_counter.items():
        key = (fragment_name, refpos)
        if key not in reformed:
            reformed[key] = Counter()
        reformed[key][codon] = count

    return dict(reformed)


@cython.cfunc
@cython.inline
@cython.returns(list)
def get_codonfreq(
    codonstat_by_fragpos: CodonCounterByFragPos,
    qualities_by_fragpos: CodonCounterByFragPos,
    frag_gene_lookup: FragmentGeneLookup
) -> List[CodFreqRow]:
    fragment_name: Header
    gene: GeneText
    gene_offset: AAPos
    refpos: AAPos
    codons: tCounter[CodonText]
    codon: CodonText
    count: int
    qua: int
    total: int
    rows: List[CodFreqRow] = []
    ordered_genes: List[GeneText] = list(unique_everseen([
        gene for genes in frag_gene_lookup.values() for gene, _ in genes
    ]))

    for (fragment_name, refpos), codons in codonstat_by_fragpos.items():
        total = sum(codons.values())
        for codon, count in codons.items():
            qua = qualities_by_fragpos[(fragment_name, refpos)][codon]
            for gene, gene_offset in frag_gene_lookup[fragment_name]:
                rows.append({
                    'gene': gene,
                    'position': refpos + gene_offset,
                    'total': total,
                    'codon': codon,
                    'count': count,
                    'total_quality_score': round(qua, 2)
                })
    rows.sort(key=lambda row: (
        ordered_genes.index(row['gene']),
        row['position'],
        row['codon']
    ))
    return rows


@cython.ccall
@cython.returns(tuple)
def sam2codfreq_between(
    samfile: str,
    samfile_start: int,
    samfile_end: int,
    fragment_intervals: List[FragmentInterval],
    site_quality_cutoff: int = 0
) -> Tuple[CodonCounter, CodonCounter, int]:
    """subprocess function to call iter_poscodons and count codons

    The results of PosCodons are aggregated into codon counters to reduce
    memory usage before they are sent to the main process. This also reduces
    the computational complexity of the main process and relieves the risk of
    backpressure, which may lead to an out-of-memory issue.

    The out-of-memory issue was misidentified as a mysterious memory leak
    issue. It got worse when Cython was enabled. It turns out that Cython only
    speeded up the subprocesses and sent data to main process in shorter times.
    The main process was simply not fast enough to process such amount of huge
    data. The unprocessed data was piled in the memory of main process and
    caused out-of-memory eventually.

    The solution is simple, just processing the partial results in subprocess
    instead of in main process.
    """
    poscodons: List[PosCodon]
    fragment_name: str
    refpos: int
    codon: CodonText
    qua: int
    codonstat: CodonCounter = Counter()
    qualities: CodonCounter = Counter()
    num_row: int = 0

    for _, poscodons in iter_poscodons(
        samfile,
        samfile_start,
        samfile_end,
        fragment_intervals,
        site_quality_cutoff
    ):
        num_row += 1
        for fragment_name, refpos, codon, qua in poscodons:
            codonstat[(fragment_name, refpos, codon)] += 1
            qualities[(fragment_name, refpos, codon)] += qua

    return codonstat, qualities, num_row


def codonalign_fragments(
    samfile: str,
    ref: MainFragmentConfig,
    fragments: List[DerivedFragmentConfig],
    workers: int,
    tmpdir: str
) -> List[Tuple[str, List[FragmentInterval]]]:
    """Codon-align the reads of each gene.

    :return: BAM files, each with the genes to count the codons of
    """
    results: List[Tuple[str, List[FragmentInterval]]] = []
    refpath: str = os.path.join(tmpdir, 'ref.fas')
    with open(refpath, 'w') as fp:
        fp.write('>{}\n{}\n'.format(ref['fragmentName'], ref['refSequence']))

    # no codon alignment if explicitly defined codonAlignment=False
    unaligned = [
        fragment for fragment in fragments
        if fragment.get('codonAlignment') is False
    ]
    if unaligned:
        results.append((samfile, build_fragment_intervals(unaligned)))

    with ThreadPoolExecutor(workers) as executor:
        futures: List[Future] = []
        for idx, fragment in enumerate(fragments):
            if fragment.get('codonAlignment') is False:
                continue
            aligned: str = os.path.join(tmpdir, '{}.bam'.format(idx))
            futures.append(executor.submit(
                codonalign_reads, samfile, aligned, refpath, ref, fragment))
            results.append((aligned, build_fragment_intervals([fragment])))
        for future in futures:
            future.result()
    return results


def sam2codfreq(
    samfile: str,
    ref: MainFragmentConfig,
    fragments: List[DerivedFragmentConfig],
    workers: int,
    site_quality_cutoff: int = 0,
    log_format: str = 'text',
    include_partial_codons: bool = False,
    chunk_size: int = 25000,
    **extras: Any
) -> Tuple[CodonCounterByFragPos, CodonCounterByFragPos]:
    """Returns CodFreq rows from a SAM/BAM file

    Every read is codon-aligned by hivdb/post-align, once for each gene that
    it overlaps with. Read ends next to common insertions are realigned, see
    realign_read_ends. Then this function utilizes subprocesses to process
    alignment data from a segment of SAM/BAM file and to aggregate the results
    into a codon counter and a quality score counter. At last, the consensus
    codons are codon-aligned.

    :param samfile: str of the SAM/BAM file path
    :param ref: dict of the reference configuration
    :param fragments: list of dict of the fragment/gene configurations
    :param site_quality_cutoff: phred-score quality cutoff of each codon
                                position
    :param log_format: 'json' or 'text', default to 'text'
    :param include_partial_codons: if true output partial codons also; only for
                                   debug purpose
    :param **extras: any other variables to pass to the log method
    :return: CodFreq rows
    """

    pbar: Optional[Union[JsonProgress, tqdm]] = None
    codonstat: CodonCounter = Counter()
    qualities: CodonCounter = Counter()

    with (
        tempfile.TemporaryDirectory(prefix='codfreq') as tmpdir,
        ProcessPoolExecutor(workers) as executor
    ):
        jobs: List[Tuple[str, int, int, List[FragmentInterval], int]] = []
        total: int = 0
        bamfiles = codonalign_fragments(
            samfile, ref, fragments, workers, tmpdir)
        realigned: List[Future] = [
            executor.submit(
                realign_read_ends,
                bamfile,
                ref['refSequence'],
                intervals[0][0]
            )
            for bamfile, intervals in bamfiles
            if bamfile != samfile
        ]
        for future in realigned:
            future.result()
        for (bamfile, intervals), (num_reads, chunks) in zip(
            bamfiles,
            executor.map(
                count_and_chunk_samfile,
                [bamfile for bamfile, _ in bamfiles],
                [chunk_size] * len(bamfiles)
            )
        ):
            total += num_reads
            jobs.extend(
                (bamfile, begin, end, intervals, site_quality_cutoff)
                for begin, end in chunks
            )

        if log_format == 'json':
            pbar = JsonProgress(
                total=total, description=samfile, **extras)
        elif log_format == 'text':
            pbar = tqdm(total=total)
            pbar.set_description('Processing {}'.format(samfile))

        for partial_codonstat, partial_qualities, num_row in executor.map(
            sam2codfreq_between, *zip(*jobs)
        ):
            codonstat.update(partial_codonstat)
            qualities.update(partial_qualities)
            if pbar:
                pbar.update(num_row)
        if pbar:
            pbar.close()

    # A read keeps its frameshifts, because most of them are sequencing errors.
    # If most reads have the same frameshifts, these are real or come from the
    # aligner, for example a deletion and an insertion instead of mismatches.
    # Codon-align the consensus codons to resolve them.
    return codonalign_consensus(
        to_codon_counter_by_fragpos(codonstat),
        to_codon_counter_by_fragpos(qualities),
        ref,
        fragments
    )


def sam2codfreq_all(
    name: str,
    fnpair: Tuple[Optional[FASTQFileName], ...],
    profile: Profile,
    workers: int,
    site_quality_cutoff: int = 0,
    log_format: str = 'text',
    include_partial_codons: bool = False
) -> List[CodFreqRow]:
    refname: str
    ref: MainFragmentConfig
    fragments: List[DerivedFragmentConfig]
    ref_fragments, frag_gene_lookup = get_ref_fragments(profile)
    all_codonstat_by_fragpos: CodonCounterByFragPos = {}
    all_qualities_by_fragpos: CodonCounterByFragPos = {}
    for refname, ref, fragments in ref_fragments:
        samfile: str = name_bamfile(name, refname, is_trimmed=True)
        codonstat_by_fragpos, qualities_by_fragpos = sam2codfreq(
            samfile,
            ref,
            fragments,
            workers=workers,
            site_quality_cutoff=site_quality_cutoff,
            log_format=log_format,
            include_partial_codons=include_partial_codons,
            fastqs=fnpair
        )
        all_codonstat_by_fragpos.update(codonstat_by_fragpos)
        all_qualities_by_fragpos.update(qualities_by_fragpos)

    codfreq_rows: List[CodFreqRow] = get_codonfreq(
        all_codonstat_by_fragpos,
        all_qualities_by_fragpos,
        frag_gene_lookup
    )
    return codfreq_rows
