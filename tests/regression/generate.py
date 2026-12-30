"""Create the expected results of the regression tests.

Run it only after a change of the codon counts that was reviewed, never to make
a failing test pass::

    python -m tests.regression.generate

The results of commit d853e2e, which aligned only the consensus codons, are in
the Git history. The present results come from the first version that aligns
the codons of each read and compares each read with common gaps
(codfreq 0.3.0, post-align 0.2.1), on Python 3.13. All
differences between the two were reviewed. The programs have the versions of
the ``Dockerfile``: fastp 0.23.4, minimap2 2.26, samtools 1.17, ivar 1.4.2 and
cutadapt 5.2.

``data/*.sam.xz`` are random reads of the public SRA runs in ``READ_SETS``,
aligned by the pipeline of commit d853e2e.
The reads of ``hiv1_nanopore_rt101``, ``hiv1_nanopore_rt312``,
``sars2_illumina_s214`` and ``sars2_nanopore`` were chosen at random from those
that cover RT 101, RT 312, S 214, and S 69 to 211 or N 31 to 33. They were aligned
to the reference by minimap2 with the options of the pipeline, and cut 240
bases before and after the region.
Names and tags of the reads were removed. ``data/fastq`` has read pairs of
three of the runs.
"""

import json
import tempfile
from pathlib import Path

from .common import READ_SETS, load_xz, run_sam, save_xz
from .crafted_cases import build_cases
from .pipeline import PIPELINES, run_pipeline


def main() -> None:
    for name, (profile, _) in READ_SETS.items():
        with tempfile.TemporaryDirectory() as workdir:
            codfreq, untrans = run_sam(load_xz(f'{name}.sam.xz'), profile, workdir)
        save_xz(f'{name}.codfreq.xz', codfreq)
        save_xz(f'{name}.untrans.json.xz', untrans)
    crafted = {}
    for name, case in build_cases().items():
        with tempfile.TemporaryDirectory() as workdir:
            crafted[name] = run_sam(case.text, case.profile, workdir)
    save_xz('crafted.json.xz', json.dumps(crafted, indent=0))
    pipelines = {}
    for name in PIPELINES:
        with tempfile.TemporaryDirectory() as workdir:
            pipelines[name] = run_pipeline(name, Path(workdir))
    save_xz('pipeline.json.xz', json.dumps(pipelines, indent=0))


if __name__ == '__main__':
    main()
