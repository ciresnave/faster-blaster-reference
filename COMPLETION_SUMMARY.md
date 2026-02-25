# Coverage Completion Summary (Report-Driven)

Last updated: 2026-02-25

This summary is synchronized to the regenerated coverage reports in `build/`.

## Current Status

- Appendix coverage: **85.18%** (`1920/2254`, missing `334`)
- Superset refined coverage: **100.00%** (`1279/1279`, missing `0`)
- Superset scoped coverage: **100.00%** (`1683/1683`, missing `0` across 20 sections)
- Superset raw extraction: **98.95%** (`1694/1712`, 18 non-operation tokens still flagged)

## Source Artifacts

- `build/appendix_missing_summary.txt`
- `build/appendix_missing_grouped.md`
- `build/spec_coverage_missing_ops.txt`
- `build/spec_coverage_missing_ops_refined.txt`
- `build/spec_coverage_missing_ops_scoped.txt`
- `build/spec_coverage_section_breakdown.txt`

## Category Highlights

- `mkl_ext` missing count is now **0** in appendix grouping.
- Remaining appendix gaps are concentrated in:
  - `blas_lapack_style`: `268`
  - `cblas_ext`: `66`

## Regenerate

```powershell
python build/compare_appendix_to_reference.py
python build/group_appendix_missing.py
python build/verify_full_spec_ops.py
python build/verify_full_spec_ops_refined.py
python build/verify_full_spec_ops_scoped.py
python build/verify_full_spec_by_section.py
```

For a fuller narrative and interpretation, see `CURRENT_COVERAGE_STATUS.md`.

