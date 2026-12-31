"""Codon alignment of each read.

The expected codons are written by hand. The codons of the released version
are in the comments where they were different.
"""

import csv
import io
import subprocess
from collections import Counter
from pathlib import Path

import pysam  # type: ignore
import pytest

from codfreq.codonalign_reads import codonalign_reads, get_postalign_command, split_config

from .regression.common import READ_SETS, load_profile, load_xz, run_sam
from .regression.crafted_cases import SamBuilder

PR = 2253
RT = 2550
RT69 = RT + 69 * 3 - 1  # last base of RT 69


def count(sam: SamBuilder, tmp_path: Path, gene: str) -> dict[int, dict[str, int]]:
    """Counts of the codons with a gap or an insertion, and of the other codons at these positions."""
    codons: dict[int, dict[str, int]] = {}
    for row in csv.DictReader(io.StringIO(run_sam(sam.text, sam.profile, str(tmp_path))[0])):
        if row['gene'] == gene:
            codons.setdefault(int(row['position']), {})[row['codon']] = int(row['count'])
    return {pos: one for pos, one in codons.items() if any(len(codon) != 3 or '-' in codon for codon in one)}


def describe(read: pysam.AlignedSegment) -> tuple:
    return read.query_name, read.flag, tuple(read.get_aligned_pairs(matches_only=True)), read.query_sequence, read.qual


def test_minority_deletion_moves_to_the_codon(tmp_path: Path) -> None:
    """Released version: AT- and --T."""
    sam = SamBuilder('HIV1').add(PR + 60, PR + 200, copies=6)
    sam.add(PR + 60, PR + 200, (PR + 107, 'del', 3), copies=4)
    assert count(sam, tmp_path, 'PR') == {37: {'AAT': 6, '---': 4}}


def test_minority_insertion_follows_the_placement_score(tmp_path: Path) -> None:
    """RT 69 insertions are reported at different positions by the aligner.

    Released version: only the most frequent codon is corrected.
    """
    sam = SamBuilder('HIV1').add(RT + 150, RT + 260, copies=6)
    sam.add(RT + 150, RT + 260, (RT69, 'ins', 'AGTTCT'), copies=2)
    sam.add(RT + 150, RT + 260, (RT69 - 3, 'ins', 'AGTTCT'), copies=2)
    codons = count(sam, tmp_path, 'RT')
    assert set(codons) == {69}
    assert {len(codon): number for codon, number in codons[69].items()} == {3: 6, 9: 2}


@pytest.mark.parametrize('distance', [4, 7, 13])
def test_sequencing_errors_stay_frameshifts(distance: int, tmp_path: Path) -> None:
    """An inserted and a deleted base must not become false mutations."""
    pos = PR + 100
    sam = SamBuilder('HIV1').add(PR + 60, PR + 200, copies=9)
    sam.add(PR + 60, PR + 200, (pos, 'del', 1), (pos + distance, 'ins', 'G'))
    output = csv.DictReader(io.StringIO(run_sam(sam.text, sam.profile, str(tmp_path))[0]))
    changed = [row['codon'] for row in output if row['gene'] == 'PR' and row['count'] == '1']
    assert any('-' in codon for codon in changed)
    assert any(len(codon) == 4 for codon in changed)
    normal = [codon for codon in changed if len(codon) == 3 and '-' not in codon]
    assert normal == []


def test_frameshifts_of_the_majority_are_resolved(tmp_path: Path) -> None:
    """Such gaps come from the aligner, which prefers them to mismatches."""
    sam = SamBuilder('HIV1').add(PR + 60, PR + 200, (PR + 100, 'del', 1), (PR + 107, 'ins', 'G'), copies=9)
    assert count(sam, tmp_path, 'PR') == {}


def test_overlapping_genes_have_their_own_alignment(tmp_path: Path) -> None:
    """vif and vpr overlap in different reading frames."""
    vif, vpr = 5041, 5559
    pos = vpr + 3 * 5  # first base of vpr 6, second base of vif 178
    assert (pos - vif) % 3 != 0
    sam = SamBuilder('HIV1').add(5500, 5700, copies=6).add(5500, 5700, (pos, 'del', 3), copies=4)
    for gene in ('vif', 'vpr'):
        folder = tmp_path / gene
        folder.mkdir()
        codons = count(sam, folder, gene)
        assert [one.get('---') for one in codons.values()] == [4]


def test_codon_alignment_can_be_turned_off(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    def load(name: str) -> dict:
        profile = load_profile(name)
        for one in profile['fragmentConfig']:
            if one['fragmentName'] == 'PR':
                one['codonAlignment'] = False
        return profile

    monkeypatch.setattr('tests.regression.common.load_profile', load)
    sam = SamBuilder('HIV1').add(PR + 60, PR + 200, (PR + 107, 'del', 3), copies=3)
    (tmp_path / 'PR').mkdir()
    (tmp_path / 'pol').mkdir()
    assert count(sam, tmp_path / 'PR', 'PR') == {36: {'AT-': 3}, 37: {'--T': 3}}
    assert [list(one) for one in count(sam, tmp_path / 'pol', 'pol').values()] == [['---']]


def test_no_reads(tmp_path: Path) -> None:
    codfreq, _ = run_sam(SamBuilder('HIV1').text, 'HIV1', str(tmp_path))
    assert codfreq.count('\n') == 1


@pytest.mark.parametrize('name', READ_SETS)
def test_reads_without_gaps_do_not_change(name: str, tmp_path: Path) -> None:
    profile = load_profile(READ_SETS[name][0])
    lines = load_xz(f'{name}.sam.xz').splitlines(keepends=True)
    sam = ''.join(line for line in lines if line[0] == '@' or not set('ID') & set(line.split('\t')[5]))
    (tmp_path / 'in.sam').write_text(sam)
    bam = str(tmp_path / 'in.bam')
    pysam.sort('-o', bam, str(tmp_path / 'in.sam'))
    pysam.index(bam)
    for ref in profile['fragmentConfig']:
        if 'refSequence' not in ref:
            continue
        refpath = tmp_path / 'ref.fa'
        refpath.write_text(f'>{ref["fragmentName"]}\n{ref["refSequence"]}\n')
        for fragment in profile['fragmentConfig']:
            if fragment.get('fromFragment') != ref['fragmentName'] or fragment.get('codonAlignment') is False:
                continue
            out = str(tmp_path / 'out.bam')
            codonalign_reads(bam, out, str(refpath), ref, fragment)
            with pysam.AlignmentFile(bam) as before, pysam.AlignmentFile(out) as after:
                # reads between two exons may be left out
                expected, found = (
                    {
                        describe(read)
                        for read in reads
                        if any(read.get_overlap(start - 1, end) for start, end in fragment['refRanges'])
                    }
                    for reads in (before, after)
                )
                assert found == expected


def test_split_config() -> None:
    # one range, scores count from the start of the gene
    score = '207/3ins:20,207/6ins:30,300del:5'
    assert split_config({'relGapPlacementScore': score}, [(RT, RT + 1679)]) == [
        (RT, RT + 1679, f'{RT + 206}/3ins:20,{RT + 206}/6ins:30,{RT + 299}del:5')
    ]
    # a part of the gene; each part only gets its own scores
    assert split_config({'relRefStart': 4, 'relRefEnd': 12, 'relGapPlacementScore': '3ins:1,6ins:2'}, [(101, 160)]) == [
        (104, 112, '106ins:2')
    ]
    # two ranges, the second one continues the positions of the first
    assert split_config({'relGapPlacementScore': '6ins:1,7ins:2'}, [(11, 16), (101, 106)]) == [
        (11, 16, '16ins:1'),
        (101, 106, '101ins:2'),
    ]
    # a codon of two ranges cannot be aligned and is left out
    assert split_config({}, [(11, 17), (101, 105)]) == [(11, 16, ''), (103, 105, '')]
    assert split_config({'relRefStart': 1, 'relRefEnd': 6}, [(11, 16), (101, 106)]) == [(11, 16, '')]


@pytest.mark.parametrize('name', ['HIV1', 'SARS2', 'SEV'])
def test_every_gene_starts_in_its_reading_frame(name: str) -> None:
    for fragment in load_profile(name)['fragmentConfig']:
        if 'refRanges' not in fragment:
            continue
        # a base can be in both ranges (ribosomal slippage)
        positions = [pos for start, end in fragment['refRanges'] for pos in range(start, end + 1)]
        frames = {(pos, index % 3) for index, pos in enumerate(positions)}
        for config in fragment.get('codonAlignment') or [{}]:
            for start, end, _ in split_config(config, fragment['refRanges']):
                assert (start, 0) in frames
                assert (end, 2) in frames


def test_default_settings() -> None:
    command = get_postalign_command('ref.fa', {'refRanges': [(1, 9)]})
    assert Counter(command)['codon-alignment'] == 1
    assert command[command.index('--min-gap-distance') + 1] == '30'
    assert command[command.index('--window-size') + 1] == '10'
    assert '--keep-frameshifts' in command
    assert '--compare-reads' in command


def test_failures_are_reported(tmp_path: Path) -> None:
    ref = {'fragmentName': 'ref', 'refSequence': 'ACGTACGTA'}
    (tmp_path / 'ref.fa').write_text('>ref\nACGTACGTA\n')
    with pytest.raises(subprocess.CalledProcessError):
        codonalign_reads(
            str(tmp_path / 'missing.bam'),
            str(tmp_path / 'out.bam'),
            str(tmp_path / 'ref.fa'),
            ref,  # type: ignore[arg-type]
            {'refRanges': [(1, 9)]},
        )
