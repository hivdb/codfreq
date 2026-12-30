"""Compile the modules that handle every read. ``pyproject.toml`` has the rest."""

from Cython.Build import cythonize  # type: ignore
from setuptools import Extension, setup  # type: ignore

MODULES = [
    'samfile_helper',
    'paired_reads',
    'posnas',
    'poscodons',
    'realign_read_ends',
    'sam2codfreq',
    'codonalign_consensus',
    'sam2consensus',
]

setup(
    ext_modules=cythonize(
        [Extension(f'codfreq.{name}', [f'codfreq/{name}.py']) for name in MODULES],
        compiler_directives={'language_level': '3'},
    ),
)
