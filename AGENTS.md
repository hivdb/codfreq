# AGENTS.md

This repo uses automation agents (local or CI) to keep code healthy and consistent. Keep this document short and actionable.

## Targets (what agents must ensure)
- **Package management**: `uv` is the only environment and dependency manager. Dependencies are in `pyproject.toml`, `uv.lock` pins them. Work on every read belongs in post-align (Rust), so there is nothing to compile here.
- **Python**: use **Python 3.13**, also in the `Dockerfile` and CI.
- **Programs**: fastp, minimap2, samtools and ivar come from bioconda. `programs/*.yml` has their versions, for the `Dockerfile` and CI.
- **Static checks**: enforce `mypy` and `flake8` on all tracked Python files.
- **Tests**: run `pytest`. Never renew the expected codon counts in `tests/regression` to make a failing test pass. Renew them only for a wanted change, after reviewing every difference (see `tests/regression/generate.py`).
- **Deployment**: `cdk/` has its own environment and tests (`make cdk-test`), see `cdk/README.md`.
- **Docs**: use **Sphinx docstring style**. When you touch a file, add/refresh docstrings.
- **Dependencies**: keep them up to date with minimal, safe upgrades.
- **Changes**: when you touch code, you also add/update tests.
- **Cleanup**: remove unused and unexposed code.


## Quickstart (local)
```bash
make install-dev      # uv sync
make test             # uv run pytest

uv run flake8 .
uv run mypy codfreq
```

CI (`.github/workflows/test.yml`) runs the tests on the source code and on the Docker image.

## Sphinx docstring style (minimal rules)
- Use Sphinx fields: `:param name:`, `:type name:`, `:returns:`, `:rtype:`, `:raises:`.
- Document public functions, classes, and non-trivial private helpers you modify.
- Keep docstrings accurate to code behavior and types.

## Dependency hygiene
```bash
uv lock --upgrade                 # all packages
uv lock --upgrade-package <pkg>
uv sync
```
- Commit `uv.lock`.
- Run tests and type checks after any upgrade.

## Pre-commit (recommended)
```bash
uv tool install pre-commit
pre-commit install
# Example hooks: flake8, mypy (via local hook), trailing-whitespace, end-of-file-fixer
```

## Pull request checklist
- [ ] Code runs on Python 3.13.
- [ ] Added/updated tests for all touched code.
- [ ] `flake8` and `mypy` pass.
- [ ] `pytest` passes.
- [ ] Docstrings updated using Sphinx style.
- [ ] Dependencies updated if relevant and tests still pass.
