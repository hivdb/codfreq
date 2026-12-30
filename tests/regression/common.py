"""Shared by the regression tests and the script that creates their data."""

import csv
import io
import json
import lzma
import os
from pathlib import Path

import pysam  # type: ignore

from codfreq.filename_helper import name_bamfile
from codfreq.sam2codfreq import CODFREQ_HEADER, sam2codfreq_all
from codfreq.sam2consensus import create_untrans_region_consensus

DATA = Path(__file__).parent / 'data'
PROFILES = Path(__file__).parents[2] / 'profiles'

# Name of the read set: (profile, SRA run)
READ_SETS = {
    'hiv1_illumina_rt69': ('HIV1', 'SRR8676686'),
    'hiv1_illumina_genome': ('HIV1', 'ERR648237'),
    'hiv1_illumina_env': ('HIV1', 'SRR11534948'),
    'hiv1_ion_torrent_pol': ('HIV1', 'SRR8280905'),
    'hiv1_ion_torrent': ('HIV1', 'SRR8286358'),
    'hiv1_ls454': ('HIV1', 'ERR102549'),
    'hiv1_ls454_junior': ('HIV1', 'SRR6961058'),
    'hiv1_nanopore': ('HIV1', 'ERR3764289'),
    'hiv1_nanopore_rt101': ('HIV1', 'DRR315083'),
    'hiv1_nanopore_rt312': ('HIV1', 'DRR315077'),
    'hiv1_pacbio': ('HIV1', 'SRR8280899'),
    'sars2_illumina': ('SARS2', 'ERR9595748'),
    'sars2_illumina_s214': ('SARS2', 'SRR17683668'),
    'sars2_nanopore': ('SARS2', 'SRR17978879'),
    'sudan_illumina': ('SEV', 'SRR30752807'),
}


def load_profile(name: str) -> dict:
    with open(PROFILES / f'{name}.json') as fp:
        return json.load(fp)


def load_xz(name: str) -> str:
    return lzma.decompress((DATA / name).read_bytes()).decode()


def save_xz(name: str, text: str) -> None:
    (DATA / name).write_bytes(lzma.compress(text.encode(), preset=9 | lzma.PRESET_EXTREME))


def main_reference(profile: dict) -> tuple[str, str]:
    """Name and sequence of the reference that reads are aligned to."""
    ((name, seq),) = [
        (one['fragmentName'], one['refSequence']) for one in profile['fragmentConfig'] if one.get('refSequence')
    ]
    return name, seq


def run_sam(sam: str, profile_name: str, workdir: str, **options: int) -> tuple[str, str]:
    """Count the codons of a SAM text like ``fastq2codfreq`` does after the alignment.

    :returns: content of the ``.codfreq`` and of the ``.untrans.json`` file
    """
    profile = load_profile(profile_name)
    name = os.path.join(workdir, 'reads')
    bam = name_bamfile(name, main_reference(profile)[0])
    samfile = os.path.join(workdir, 'reads.sam')
    with open(samfile, 'w') as fp:
        fp.write(sam)
    pysam.sort('-o', bam, samfile)
    pysam.index(bam)

    output = io.StringIO()
    writer = csv.DictWriter(output, CODFREQ_HEADER, lineterminator='\n')
    writer.writeheader()
    for row in sam2codfreq_all(name, ('reads.fastq', None), profile, workers=2, log_format='json', **options):
        writer.writerow({**row, 'codon': row['codon'].decode()})
    create_untrans_region_consensus(name, profile)
    with open(f'{name}.untrans.json') as fp:
        return output.getvalue(), fp.read()
