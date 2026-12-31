import json
import cython  # type: ignore
from collections import defaultdict, Counter

from typing import (
    DefaultDict,
    Counter as tCounter,
    Tuple,
    List,
    Dict
)
from .codfreq_types import (
    NAPos,
    NAChar,
    Profile,
    FragmentConfig,
    SequenceAssemblyConfig,
    NARegionConfig,
    RegionalConsensus
)
from .posnas import iter_posnas_in_genome_region

from .filename_helper import name_bamfile


GAP = ord(b'N')
ENCODING = 'UTF-8'


@cython.cfunc
@cython.inline
@cython.returns(dict)
def make_consensus(
    nacons_lookup: Dict[Tuple[NAPos, int], NAChar],
    region: NARegionConfig
) -> RegionalConsensus:
    refpos: NAPos
    idx: int

    name: str = region['name']
    refpos_start: NAPos = region['refStart']
    refpos_end: NAPos = region['refEnd']
    consarr: bytearray = bytearray()

    for refpos in range(refpos_start, refpos_end + 1):
        idx = 0
        while True:
            try:
                na = nacons_lookup[(refpos, idx)]
            except KeyError:
                if idx == 0:
                    consarr.append(GAP)
                break
            consarr.append(na)
            idx += 1
    return {
        'name': name,
        'refStart': refpos_start,
        'refEnd': refpos_end,
        'consensus': consarr.decode(ENCODING)
    }


def sam2consensus(
    sampath: str,
    region: NARegionConfig,
) -> RegionalConsensus:
    """Get the most common nucleotides of a region.

    :param sampath: path of an indexed BAM file
    :param region: the region, usually one that is not translated
    :returns: the region with its consensus sequence
    """
    name: str
    refpos_start: NAPos
    refpos_end: NAPos
    consarr: bytearray
    refpos: NAPos
    idx: int
    na: NAChar

    nafreqs: DefaultDict[
        Tuple[NAPos, int],
        tCounter[NAChar]
    ] = defaultdict(Counter)

    for refpos, idx, na, _ in iter_posnas_in_genome_region(
        sampath,
        ref_name=region['fromFragment'],
        ref_start=region['refStart'],
        ref_end=region['refEnd']
    ):
        nafreqs[(refpos, idx)][na] += 1

    nacons_with_count_lookup: Dict[Tuple[NAPos, int], Tuple[NAChar, int]] = {
        pos: nas.most_common(1)[0]
        for pos, nas in nafreqs.items()
    }
    nacons_lookup: Dict[Tuple[NAPos, int], NAChar] = {
        (pos, idx): na
        for (pos, idx), (na, count) in nacons_with_count_lookup.items()
        if idx == 0 or
        # insertion should only be kept when it's at least as 50% common as the
        # prior nucleotide
        count * 2 > nacons_with_count_lookup.get((pos, 0), ('.', 0))[1]
    }

    r: RegionalConsensus = make_consensus(nacons_lookup, region)
    return r


@cython.ccall
@cython.returns(cython.void)
def create_untrans_region_consensus(
    seqname: str,
    profile: Profile
) -> None:

    refname: str
    samfile: str
    fragment: FragmentConfig
    region: SequenceAssemblyConfig

    results: List[RegionalConsensus] = []
    for fragment in profile['fragmentConfig']:
        if 'fromFragment' in fragment:
            continue
        refname = fragment['fragmentName']
        samfile = name_bamfile(seqname, refname, is_trimmed=True)
        for region in profile['sequenceAssemblyConfig']:
            if region.get('fromFragment') != refname:
                continue
            if 'name' not in region or region['name'] is None:
                continue
            if 'fromFragment' not in region or region['fromFragment'] is None:
                continue
            if 'refStart' not in region or region['refStart'] is None:
                continue
            if 'refEnd' not in region or region['refEnd'] is None:
                continue

            results.append(sam2consensus(
                samfile,
                {
                    'name': region['name'],
                    'fromFragment': region['fromFragment'],
                    'refStart': region['refStart'],
                    'refEnd': region['refEnd']
                }
            ))
    with open('{}.untrans.json'.format(seqname), 'w') as fp:
        json.dump(results, fp)
