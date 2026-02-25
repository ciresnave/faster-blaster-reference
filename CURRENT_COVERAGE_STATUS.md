# Current Coverage Status

Last updated: 2026-02-25

This document reflects the latest generated coverage artifacts in `build/`.

## Appendix Coverage (FASTER-BLASTER-OPERATIONS-LIST-APPENDIX)

Source: `build/appendix_missing_summary.txt`

- Total appendix ops: 2254
- Implemented: 1920
- Missing: 334
- Coverage: 85.18%

Category breakdown:

- `blas_lapack_style`: 268
- `cblas_ext`: 66
- `mkl_ext`: 0 (resolved)

Related files:

- `build/appendix_missing_in_reference.txt`
- `build/appendix_missing_grouped.md`

## Superset Coverage (FASTER-BLASTER-OPERATIONS-SUPERSET)

### Raw extractor view

Source: `build/spec_coverage_missing_ops.txt`

- Extracted ops: 1712
- Implemented: 1694
- Missing: 18
- Coverage: 98.95%

Note: This raw mode includes non-operation interface/type tokens (e.g., `fb_*_t` and vtable symbols), which explains the non-zero missing count.

### Refined view

Source: `build/spec_coverage_missing_ops_refined.txt`

- Extracted ops: 1279
- Missing: 0
- Coverage: 100.00%

### Scoped view (operation-bearing sections)

Sources:

- `build/spec_coverage_missing_ops_scoped.txt`
- `build/spec_coverage_section_breakdown.txt`

- Scoped sections: 20
- Extracted ops: 1683
- Missing: 0
- Coverage: 100.00%

## Regeneration Commands

From repository root:

```powershell
python build/compare_appendix_to_reference.py
python build/group_appendix_missing.py
python build/verify_full_spec_ops.py
python build/verify_full_spec_ops_refined.py
python build/verify_full_spec_ops_scoped.py
python build/verify_full_spec_by_section.py
```

## Notes

- `COMPLETION_SUMMARY.md` is now aligned to this report-driven status.
- `BUILD_SUCCESS.md` remains a historical MSVC/C17 snapshot and is not the current coverage source of truth.
