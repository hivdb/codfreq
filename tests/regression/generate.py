"""Create the expected results of the regression tests.

Run it only with a released version, never with the code under test::

    python -m tests.regression.generate

The present results come from commit d853e2e, compiled with Cython 0.29.35 and
installed with the versions in its ``requirements.txt`` (post-align cb28b83) on
Python 3.11. The programs had the versions of the ``Dockerfile``: fastp 0.23.4,
minimap2 2.26, samtools 1.17, ivar 1.4.2 and cutadapt 4.4.

``data/*.sam.xz`` are random reads of the public SRA runs in ``READ_SETS``,
aligned by the same version of this pipeline.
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
