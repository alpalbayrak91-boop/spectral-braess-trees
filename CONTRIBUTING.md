# Contributing to spectral-braess-trees

Thank you for your interest in contributing to `spectral-braess-trees`. This
repository hosts the exact tree census code, Lean 4.36.0 formal proofs, and
reproducible manuscript artifacts for the Spectral and Quantum Average-Mixing
Braess Paradox on trees.

## Ways to Contribute

- Report numerical, mathematical, or documentation issues using the issue
  templates in `.github/ISSUE_TEMPLATE/`.
- Propose independent verification scripts, census extensions, or formal proof
  simplifications.
- Improve reproducibility documentation, citation metadata (`CITATION.cff`), or
  CI checks.

## Development Workflow

1. Fork the repository and create a topic branch from `main`.
2. Keep pull requests focused on a single concern (one logical change per PR).
3. Run the full Python verification test suite locally before opening a PR:

```bash
python3 -W error::DeprecationWarning -m unittest discover -s tests -v
```

4. If your change touches any `.lean` file under `anc/` or `proofs/`, verify
   that every proof compiles cleanly with Lean 4.36.0 (`Init` only, zero
   `sorry`, zero `admit`, `--trust=0`, `-DwarningAsError=true`).
5. Verify that `CITATION.cff` and `LICENSE` (MIT) remain intact.

## Pull Request Guidelines

- Fill out `.github/PULL_REQUEST_TEMPLATE.md` with exact reproduction commands
  and local test results.
- Avoid committing temporary LaTeX build artifacts (`*.aux`, `*.log`, `*.blg`,
  `*.out`) or `__pycache__/` directories.
- By contributing, you agree that your contributions will be licensed under the
  MIT License in `LICENSE`.

## Code of Conduct

Participation in this repository is governed by our
[Code of Conduct](CODE_OF_CONDUCT.md).
