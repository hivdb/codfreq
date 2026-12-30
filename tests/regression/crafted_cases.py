"""Handmade alignments that cover gaps, gene borders and unusual SAM records.

Positions are 1-based positions of the main reference of the profile.
"""

from .common import load_profile, main_reference

HIV1 = 'HIV1'
SARS2 = 'SARS2'
SEV = 'SEV'

Edit = tuple[int, str, int | str]


def make_read(ref: str, start: int, end: int, edits: list[Edit]) -> tuple[str, str]:
    """Create a read of ``start``..``end`` and its CIGAR.

    :param edits: ``(pos, 'del', size)`` deletes from ``pos`` on, ``(pos, 'ins', bases)``
        inserts after ``pos`` and ``(pos, 'sub', bases)`` replaces from ``pos`` on
    """
    bases = {pos: ref[pos - 1] for pos in range(start, end + 1)}
    after: dict[int, str] = {}
    for pos, kind, value in edits:
        if isinstance(value, int):
            for one in range(pos, pos + value):
                bases[one] = ''
        elif kind == 'ins':
            after[pos] = value
        else:
            for offset, base in enumerate(value):
                bases[pos + offset] = base
    seq = ''
    ops: list[list] = []

    def add(op: str, size: int) -> None:
        if ops and ops[-1][1] == op:
            ops[-1][0] += size
        else:
            ops.append([size, op])

    for pos in range(start, end + 1):
        seq += bases[pos]
        add('M' if bases[pos] else 'D', 1)
        if pos in after:
            seq += after[pos]
            add('I', len(after[pos]))
    return seq, ''.join(f'{size}{op}' for size, op in ops)


class SamBuilder:
    def __init__(self, profile: str) -> None:
        self.profile = profile
        self.refname, ref = main_reference(load_profile(profile))
        self.ref = ref.upper()
        self.lines = ['@HD\tVN:1.6\tSO:unsorted', f'@SQ\tSN:{self.refname}\tLN:{len(ref)}']

    def add(self, start: int, end: int, *edits: Edit, copies: int = 1, quality: str = 'I') -> 'SamBuilder':
        seq, cigar = make_read(self.ref, start, end, list(edits))
        for _ in range(copies):
            self.raw(0, start, cigar, seq, quality * len(seq))
        return self

    def raw(self, flag: int, pos: int, cigar: str, seq: str, qual: str = '*') -> 'SamBuilder':
        name = str(len(self.lines) - 1)
        self.lines.append(f'{name}\t{flag}\t{self.refname}\t{pos}\t60\t{cigar}\t*\t0\t0\t{seq}\t{qual}')
        return self

    @property
    def text(self) -> str:
        return '\n'.join(self.lines) + '\n'


def build_cases() -> dict[str, SamBuilder]:
    rt, pr, env = 2550, 2253, 6225
    rt69 = rt + 69 * 3 - 1  # last base of RT 69
    cases = {
        'no_gaps': SamBuilder(HIV1).add(pr, pr + 296, copies=3).add(pr, pr + 296, (pr + 246, 'sub', 'GTG'), copies=2),
        'low_quality': SamBuilder(HIV1).add(pr, pr + 90, quality='#').add(pr, pr + 90, quality='!').add(pr, pr + 90),
        'partial_codons': SamBuilder(HIV1).add(pr + 1, pr + 9).add(pr + 2, pr + 10).add(pr, pr + 1).add(pr, pr),
        # the gap placement score prefers position 69
        'rt69_insertion': SamBuilder(HIV1).add(rt + 150, rt + 260, (rt69, 'ins', 'AGTTCT'), copies=5),
        'rt69_insertion_misplaced': SamBuilder(HIV1).add(rt + 150, rt + 260, (rt69 - 4, 'ins', 'AGTTCT'), copies=5),
        'rt69_insertion_minority': SamBuilder(HIV1)
        .add(rt + 150, rt + 260, copies=6)
        .add(rt + 150, rt + 260, (rt69 - 1, 'ins', 'AGT'), copies=4),
        'rt69_insertion_split': SamBuilder(HIV1).add(
            rt + 150, rt + 260, (rt69 - 5, 'ins', 'AG'), (rt69 + 2, 'ins', 'TTCT'), copies=5
        ),
        'in_insertion': SamBuilder(HIV1).add(4230 + 690, 5093, (4230 + 763, 'ins', 'GGAAGT'), copies=4),
        'mixed_insertions': SamBuilder(HIV1)
        .add(rt + 150, rt + 260, (rt69, 'ins', 'AGT'), copies=3)
        .add(rt + 150, rt + 260, (rt69, 'ins', 'AGTTCT'), copies=3)
        .add(rt + 150, rt + 260, (rt69 - 3, 'ins', 'A'), copies=2),
        # overlapping genes: vif and vpr, vpr and tat, env and rev
        'gene_overlap': SamBuilder(HIV1)
        .add(5500, 5900, (5580, 'del', 3), (5840, 'ins', 'GCA'), copies=3)
        .add(8300, 8700, (8400, 'del', 6), copies=3),
        # vpr skips one base of the reference
        'vpr_skipped_base': SamBuilder(HIV1).add(5700, 5850, copies=2).add(5700, 5850, (5771, 'del', 3), copies=3),
        'tat_rev_exons': SamBuilder(HIV1)
        .add(5970, 6060, (6041, 'del', 3), copies=3)
        .add(8370, 8480, (8381, 'del', 3), copies=3),
        'long_deletion': SamBuilder(HIV1).add(env + 380, env + 640, (env + 401, 'del', 90), copies=4),
        'unusual_records': SamBuilder(HIV1),
        'far_reads': SamBuilder(HIV1).add(1, 200).add(9450, 9700).add(790, 900),
        'sars2_spike_69_70': SamBuilder(SARS2).add(21563 + 150, 21563 + 330, (21563 + 202, 'del', 6), copies=4),
        'sars2_spike_156_158': SamBuilder(SARS2).add(21563 + 420, 21563 + 530, (21563 + 466, 'del', 6), copies=4),
        'sars2_spike_214_insertion': SamBuilder(SARS2).add(
            21563 + 580, 21563 + 700, (21563 + 630, 'del', 3), (21563 + 641, 'ins', 'GAGCCAGAA'), copies=4
        ),
        'sars2_nsp6': SamBuilder(SARS2).add(11200, 11400, (11288, 'del', 9), copies=4),
        # RdRP is read across the ribosomal slippage site
        'sars2_slippage': SamBuilder(SARS2).add(13430, 13530, copies=2).add(13430, 13530, (13460, 'del', 3), copies=3),
        'sars2_orf7': SamBuilder(SARS2).add(27700, 27930, (27750, 'del', 6), copies=3),
        'sudan_gp_slippage': SamBuilder(SEV)
        .add(6830, 6990, copies=2)
        .add(6830, 6990, (6880, 'ins', 'A'), copies=3)
        .add(6830, 6990, (6890, 'del', 3), copies=4),
    }
    # deletions and insertions of each size at each position of a codon
    for size in (1, 2, 3, 4, 6):
        for frame in range(3):
            pos = pr + 120 + frame
            cases[f'deletion_{size}_{frame}'] = SamBuilder(HIV1).add(pr + 60, pr + 200, (pos, 'del', size), copies=3)
            cases[f'insertion_{size}_{frame}'] = SamBuilder(HIV1).add(
                pr + 60, pr + 200, (pos, 'ins', 'GATTAC'[:size]), copies=3
            )
    # an insertion and a deletion that are close to each other
    for distance in (2, 7, 14, 20, 40):
        cases[f'compensated_{distance}'] = SamBuilder(HIV1).add(
            pr + 60, pr + 200, (pr + 100, 'del', 1), (pr + 100 + distance, 'ins', 'G'), copies=3
        )
        cases[f'split_deletion_{distance}'] = SamBuilder(HIV1).add(
            pr + 60, pr + 200, (pr + 100, 'del', 1), (pr + 100 + distance, 'del', 2), copies=3
        )

    unusual = cases['unusual_records']
    seq = unusual.ref[pr - 1 : pr + 59]
    unusual.raw(0, pr, '60M', seq)  # no qualities
    unusual.raw(16, pr, '60M', seq, 'I' * 60)
    unusual.raw(256, pr, '60M', '*')  # secondary, no sequence
    unusual.raw(2048, pr, '10H60M5H', seq, 'I' * 60)
    unusual.raw(0, pr, '4S60M3S', 'ACGT' + seq + 'GGG', 'I' * 67)
    unusual.raw(0, pr, '3I57M', seq, 'I' * 60)  # starts with an insertion
    unusual.raw(0, pr, '57M3I', seq, 'I' * 60)
    unusual.raw(0, pr, '30M9N30M', seq, 'I' * 60)
    unusual.raw(0, pr, '30=30X', seq, 'I' * 60)
    unusual.raw(0, pr, '30M3D3I27M', seq, 'I' * 60)
    return cases
