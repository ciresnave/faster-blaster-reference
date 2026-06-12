# Canonical Namespace Audit

Generated: 2026-05-17T20:44:56.069842+00:00

## Summary

- Canonical operations: 3054
- Implemented operations detected in faster-blaster-reference: 3054
- Missing operations: 0
- Direct dedicated test coverage: 3054
- Indirect or aggregate-only test coverage: 0
- No detected test reference: 0
- Implemented + direct tests: 3054
- Implemented + indirect tests: 0
- Implemented + no detected tests: 0

## Section Summary

| Section | Total | Implemented | Missing | Direct | Indirect | No test ref |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| BLAS Level 1 | 49 | 49 | 0 | 49 | 0 | 0 |
| BLAS Level 2 | 70 | 70 | 0 | 70 | 0 | 0 |
| BLAS Level 3 | 38 | 38 | 0 | 38 | 0 | 0 |
| LAPACK | 1165 | 1165 | 0 | 1165 | 0 | 0 |
| ScaLAPACK | 312 | 312 | 0 | 312 | 0 | 0 |
| Extended BLAS | 174 | 174 | 0 | 174 | 0 | 0 |
| MKL extensions | 43 | 43 | 0 | 43 | 0 | 0 |
| DNN primitives | 53 | 53 | 0 | 53 | 0 | 0 |
| FFT | 39 | 39 | 0 | 39 | 0 | 0 |
| Sparse linear algebra | 58 | 58 | 0 | 58 | 0 | 0 |
| Tensor/RNG/collectives | 117 | 117 | 0 | 117 | 0 | 0 |
| Statistics + ML | 24 | 24 | 0 | 24 | 0 | 0 |
| Parallel primitives | 35 | 35 | 0 | 35 | 0 | 0 |
| Chemistry / Physics | 8 | 8 | 0 | 8 | 0 | 0 |
| Vector math | 33 | 33 | 0 | 33 | 0 | 0 |
| Spline interpolation | 16 | 16 | 0 | 16 | 0 | 0 |
| GEMM / LPGEMM fused | 32 | 32 | 0 | 32 | 0 | 0 |
| Additional canonical ops | 788 | 788 | 0 | 788 | 0 | 0 |

## Missing Operations (sample)

None.

## Direct Dedicated Test Coverage (sample)

- sasum (BLAS Level 1)
- dasum (BLAS Level 1)
- scasum (BLAS Level 1)
- dzasum (BLAS Level 1)
- saxpy (BLAS Level 1)
- daxpy (BLAS Level 1)
- caxpy (BLAS Level 1)
- zaxpy (BLAS Level 1)
- scopy (BLAS Level 1)
- dcopy (BLAS Level 1)
- ccopy (BLAS Level 1)
- zcopy (BLAS Level 1)
- sdot (BLAS Level 1)
- ddot (BLAS Level 1)
- cdotc (BLAS Level 1)
- zdotc (BLAS Level 1)
- cdotu (BLAS Level 1)
- zdotu (BLAS Level 1)
- zdrot (BLAS Level 1)
- sdsdot (BLAS Level 1)
- dsdot (BLAS Level 1)
- isamax (BLAS Level 1)
- idamax (BLAS Level 1)
- icamax (BLAS Level 1)
- izamax (BLAS Level 1)
- snrm2 (BLAS Level 1)
- dnrm2 (BLAS Level 1)
- scnrm2 (BLAS Level 1)
- dznrm2 (BLAS Level 1)
- srot (BLAS Level 1)
- drot (BLAS Level 1)
- crot (BLAS Level 1)
- zrot (BLAS Level 1)
- srotg (BLAS Level 1)
- drotg (BLAS Level 1)
- srotm (BLAS Level 1)
- drotm (BLAS Level 1)
- srotmg (BLAS Level 1)
- drotmg (BLAS Level 1)
- sscal (BLAS Level 1)
- ... and 3014 more in canonical_namespace_audit.json

## Indirect or Aggregate-Only Test Coverage (sample)

None.

## No Detected Test Reference (sample)

None.
