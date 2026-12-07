## Summary
Briefly describe what this pull request changes and why.

## Related Issue
Closes # (if applicable)

## Verification
- [ ] `python3 -W error::DeprecationWarning -m unittest discover -s tests -v` passes locally
- [ ] Lean files (if modified) compile with zero `sorry` / `admit` under Lean 4.36.0
- [ ] No temporary build artifacts (`*.aux`, `*.log`, `__pycache__`) included
- [ ] Changes follow `CONTRIBUTING.md` and `CODE_OF_CONDUCT.md`

## Local Test Output
Paste the summary line of your local test run.
