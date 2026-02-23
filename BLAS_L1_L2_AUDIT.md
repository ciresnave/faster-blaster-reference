# BLAS Level 1 & 2: Comprehensive Implementation Audit

## BLAS Level 1: 56 Operations

### Rotation Operations (14)

- [ ] SROTG - Generate Givens rotation (single precision)
- [ ] DROTG - Generate Givens rotation (double precision)
- [ ] CROTG - Generate Givens rotation (complex single)
- [ ] ZROTG - Generate Givens rotation (complex double)
- [ ] SROTMG - Generate modified Givens rotation (single)
- [ ] DROTMG - Generate modified Givens rotation (double)
- [ ] SROT - Apply Givens rotation (single)
- [ ] DROT - Apply Givens rotation (double)
- [ ] CROT - Apply Givens rotation (complex single)
- [ ] ZROT - Apply Givens rotation (complex double)
- [ ] CSROT - Apply plane rotation (real cosine/sine, complex vectors)
- [ ] ZDROT - Apply plane rotation (real cosine/sine, complex double vectors)
- [ ] SROTM - Apply modified Givens rotation (single)
- [ ] DROTM - Apply modified Givens rotation (double)

### Vector Operations (32)

- [ ] SSWAP - Swap vectors (single)
- [ ] DSWAP - Swap vectors (double)
- [ ] CSWAP - Swap vectors (complex single)
- [ ] ZSWAP - Swap vectors (complex double)
- [ ] SSCAL - Scale vector (single)
- [ ] DSCAL - Scale vector (double)
- [ ] CSCAL - Scale vector (complex single)
- [ ] ZSCAL - Scale vector (complex double)
- [ ] CSSCAL - Scale complex vector by real scalar (single)
- [ ] ZDSCAL - Scale complex vector by real scalar (double)
- [ ] SCOPY - Copy vector (single)
- [ ] DCOPY - Copy vector (double)
- [ ] CCOPY - Copy vector (complex single)
- [ ] ZCOPY - Copy vector (complex double)
- [ ] SAXPY - Vector sum Y := a*X + Y (single)
- [ ] DAXPY - Vector sum Y := a*X + Y (double)
- [ ] CAXPY - Vector sum Y := a*X + Y (complex single)
- [ ] ZAXPY - Vector sum Y := a*X + Y (complex double)
- [ ] SDOT - Dot product (single)
- [ ] DDOT - Dot product (double)
- [ ] CDOTU - Dot product unconjugated (complex single)
- [ ] ZDOTU - Dot product unconjugated (complex double)
- [ ] CDOTC - Dot product conjugated (complex single)
- [ ] ZDOTC - Dot product conjugated (complex double)
- [ ] SNRM2 - Euclidean norm (single)
- [ ] DNRM2 - Euclidean norm (double)
- [ ] SCNRM2 - Euclidean norm (complex single, returns real)
- [ ] DZNRM2 - Euclidean norm (complex double, returns real)
- [ ] SASUM - Sum of absolute values (single)
- [ ] DASUM - Sum of absolute values (double)
- [ ] SCASUM - Sum of absolute values (complex single, returns real)
- [ ] DZASUM - Sum of absolute values (complex double, returns real)

### Indexing Operations (4)

- [ ] ISAMAX - Index of maximum absolute value (single)
- [ ] IDAMAX - Index of maximum absolute value (double)
- [ ] ICAMAX - Index of maximum absolute value (complex single)
- [ ] IZAMAX - Index of maximum absolute value (complex double)

### Extended Precision Operations (6 - but 4 are already counted above)

- [ ] SDSDOT - Single precision dot with double accumulation (NEW)
- [ ] DSDOT - Double precision dot with single inputs (NEW)
- [ ] SROTMG - (already counted in Rotation Operations)
- [ ] DROTMG - (already counted in Rotation Operations)
- [ ] SROTM - (already counted in Rotation Operations)
- [ ] DROTM - (already counted in Rotation Operations)

**Total Unique L1 Operations: 56**

---

## BLAS Level 2: 90 Operations

### General Matrix Operations (14)

- [ ] SGEMV - General matrix-vector multiply (single)
- [ ] DGEMV - General matrix-vector multiply (double)
- [ ] CGEMV - General matrix-vector multiply (complex single)
- [ ] ZGEMV - General matrix-vector multiply (complex double)
- [ ] SGBMV - General banded matrix-vector multiply (single)
- [ ] DGBMV - General banded matrix-vector multiply (double)
- [ ] CGBMV - General banded matrix-vector multiply (complex single)
- [ ] ZGBMV - General banded matrix-vector multiply (complex double)
- [ ] SGER - General rank-1 update (single)
- [ ] DGER - General rank-1 update (double)
- [ ] CGERU - General rank-1 update, unconjugated (complex single)
- [ ] ZGERU - General rank-1 update, unconjugated (complex double)
- [ ] CGERC - General rank-1 update, conjugated (complex single)
- [ ] ZGERC - General rank-1 update, conjugated (complex double)

### Symmetric Matrix Operations (28)

- [ ] SSYMV - Symmetric matrix-vector multiply (single)
- [ ] DSYMV - Symmetric matrix-vector multiply (double)
- [ ] CSYMV - Symmetric matrix-vector multiply (complex single)
- [ ] ZSYMV - Symmetric matrix-vector multiply (complex double)
- [ ] SSYR - Symmetric rank-1 update (single)
- [ ] DSYR - Symmetric rank-1 update (double)
- [ ] CSYR - Symmetric rank-1 update (complex single)
- [ ] ZSYR - Symmetric rank-1 update (complex double)
- [ ] SSYR2 - Symmetric rank-2 update (single)
- [ ] DSYR2 - Symmetric rank-2 update (double)
- [ ] CSYR2 - Symmetric rank-2 update (complex single)
- [ ] ZSYR2 - Symmetric rank-2 update (complex double)
- [ ] SSBMV - Symmetric banded matrix-vector multiply (single)
- [ ] DSBMV - Symmetric banded matrix-vector multiply (double)
- [ ] CSBMV - Symmetric banded matrix-vector multiply (complex single)
- [ ] ZSBMV - Symmetric banded matrix-vector multiply (complex double)
- [ ] SSPMV - Symmetric packed matrix-vector multiply (single)
- [ ] DSPMV - Symmetric packed matrix-vector multiply (double)
- [ ] CSPMV - Symmetric packed matrix-vector multiply (complex single)
- [ ] ZSPMV - Symmetric packed matrix-vector multiply (complex double)
- [ ] SSPR - Symmetric packed rank-1 update (single)
- [ ] DSPR - Symmetric packed rank-1 update (double)
- [ ] CSPR - Symmetric packed rank-1 update (complex single)
- [ ] ZSPR - Symmetric packed rank-1 update (complex double)
- [ ] SSPR2 - Symmetric packed rank-2 update (single)
- [ ] DSPR2 - Symmetric packed rank-2 update (double)
- [ ] CSPR2 - Symmetric packed rank-2 update (complex single)
- [ ] ZSPR2 - Symmetric packed rank-2 update (complex double)

### Hermitian Matrix Operations (14 - complex only)

- [ ] CHEMV - Hermitian matrix-vector multiply (complex single)
- [ ] ZHEMV - Hermitian matrix-vector multiply (complex double)
- [ ] CHER - Hermitian rank-1 update (complex single)
- [ ] ZHER - Hermitian rank-1 update (complex double)
- [ ] CHER2 - Hermitian rank-2 update (complex single)
- [ ] ZHER2 - Hermitian rank-2 update (complex double)
- [ ] CHBMV - Hermitian banded matrix-vector multiply (complex single)
- [ ] ZHBMV - Hermitian banded matrix-vector multiply (complex double)
- [ ] CHPMV - Hermitian packed matrix-vector multiply (complex single)
- [ ] ZHPMV - Hermitian packed matrix-vector multiply (complex double)
- [ ] CHPR - Hermitian packed rank-1 update (complex single)
- [ ] ZHPR - Hermitian packed rank-1 update (complex double)
- [ ] CHPR2 - Hermitian packed rank-2 update (complex single)
- [ ] ZHPR2 - Hermitian packed rank-2 update (complex double)

### Triangular Matrix Operations (24)

- [ ] STRMV - Triangular matrix-vector multiply (single)
- [ ] DTRMV - Triangular matrix-vector multiply (double)
- [ ] CTRMV - Triangular matrix-vector multiply (complex single)
- [ ] ZTRMV - Triangular matrix-vector multiply (complex double)
- [ ] STRSV - Triangular system solve (single)
- [ ] DTRSV - Triangular system solve (double)
- [ ] CTRSV - Triangular system solve (complex single)
- [ ] ZTRSV - Triangular system solve (complex double)
- [ ] STBMV - Triangular banded matrix-vector multiply (single)
- [ ] DTBMV - Triangular banded matrix-vector multiply (double)
- [ ] CTBMV - Triangular banded matrix-vector multiply (complex single)
- [ ] ZTBMV - Triangular banded matrix-vector multiply (complex double)
- [ ] STBSV - Triangular banded system solve (single)
- [ ] DTBSV - Triangular banded system solve (double)
- [ ] CTBSV - Triangular banded system solve (complex single)
- [ ] ZTBSV - Triangular banded system solve (complex double)
- [ ] STPMV - Triangular packed matrix-vector multiply (single)
- [ ] DTPMV - Triangular packed matrix-vector multiply (double)
- [ ] CTPMV - Triangular packed matrix-vector multiply (complex single)
- [ ] ZTPMV - Triangular packed matrix-vector multiply (complex double)
- [ ] STPSV - Triangular packed system solve (single)
- [ ] DTPSV - Triangular packed system solve (double)
- [ ] CTPSV - Triangular packed system solve (complex single)
- [ ] ZTPSV - Triangular packed system solve (complex double)

**Total L2 Operations: 90**

---

## Implementation Coverage Standards

Each operation MUST have:

1. **Reference Implementation (`*_ref`)** - C23 compliant, portable, readable
2. **CBLAS Wrapper (`cblas_*`)** - C calling convention
3. **Fortran Wrapper (`*_`)** - Fortran calling convention  
4. **Header Declarations** - All three variants declared
5. **Unit Tests** - At least 2-3 test cases per operation
6. **C23 Compliance** - Use `float _Complex` / `double _Complex`, not `float_complex` typedef

---

## Status Summary

| Category | Total | Implemented | % Complete |
|----------|-------|-------------|-----------|
| L1 Rotation | 14 | TBD | TBD |
| L1 Vector | 32 | TBD | TBD |
| L1 Indexing | 4 | TBD | TBD |
| L1 Extended | 2 new | TBD | TBD |
| **L1 Total** | **56** | **TBD** | **TBD** |
| L2 General | 14 | TBD | TBD |
| L2 Symmetric | 28 | TBD | TBD |
| L2 Hermitian | 14 | TBD | TBD |
| L2 Triangular | 24 | TBD | TBD |
| **L2 Total** | **90** | **TBD** | **TBD** |
| **TOTAL** | **146** | **TBD** | **TBD** |
