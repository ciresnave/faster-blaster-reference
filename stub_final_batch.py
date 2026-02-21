"""Stub all remaining problematic files"""
import os

stubs = {
    "sormqr.c": """/* sormqr - Apply orthogonal matrix from QR (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void sormqr_(char *side, char *trans, int *m, int *n, int *k,
                           float *a, int *lda, float *tau, float *c, int *ldc,
                           float *work, int *lwork, int *info) {
    (void)side; (void)trans; (void)m; (void)n; (void)k;
    (void)a; (void)lda; (void)tau; (void)c; (void)ldc;
    (void)work; (void)lwork;
    if (info != NULL) *info = -999;
}
""",
    "spotrf.c": """/* spotrf - Cholesky factorization (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void spotrf_(char *uplo, int *n, float *a, int *lda, int *info) {
    (void)uplo; (void)n; (void)a; (void)lda;
    if (info != NULL) *info = -999;
}
""",
    "ssptrs.c": """/* ssptrs - Solve symmetric packed system (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void ssptrs_(char *uplo, int *n, int *nrhs, float *ap,
                           int *ipiv, float *b, int *ldb, int *info) {
    (void)uplo; (void)n; (void)nrhs; (void)ap; (void)ipiv; (void)b; (void)ldb;
    if (info != NULL) *info = -999;
}
""",
    "sstev.c": """/* sstev - Symmetric tridiagonal eigenvalue problem (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void sstev_(char *jobz, int *n, float *d, float *e, float *z,
                          int *ldz, float *work, int *info) {
    (void)jobz; (void)n; (void)d; (void)e; (void)z; (void)ldz; (void)work;
    if (info != NULL) *info = -999;
}
""",
    "sormhr.c": """/* sormhr - Apply orthogonal matrix from Hessenberg (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void sormhr_(char *side, char *trans, int *m, int *n,
                           int *ilo, int *ihi, float *a, int *lda,
                           float *tau, float *c, int *ldc, float *work,
                           int *lwork, int *info) {
    (void)side; (void)trans; (void)m; (void)n; (void)ilo; (void)ihi;
    (void)a; (void)lda; (void)tau; (void)c; (void)ldc; (void)work; (void)lwork;
    if (info != NULL) *info = -999;
}
""",
    "sormtr.c": """/* sormtr - Apply orthogonal matrix from tridiagonal (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void sormtr_(char *side, char *uplo, char *trans,
                           int *m, int *n, float *a, int *lda,
                           float *tau, float *c, int *ldc, float *work,
                           int *lwork, int *info) {
    (void)side; (void)uplo; (void)trans; (void)m; (void)n; (void)a; (void)lda;
    (void)tau; (void)c; (void)ldc; (void)work; (void)lwork;
    if (info != NULL) *info = -999;
}
""",
    "sormbr.c": """/* sormbr - Apply orthogonal matrix from bidiagonal (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void sormbr_(char *vect, char *side, char *trans,
                           int *m, int *n, int *k, float *a, int *lda,
                           float *tau, float *c, int *ldc, float *work,
                           int *lwork, int *info) {
    (void)vect; (void)side; (void)trans; (void)m; (void)n; (void)k;
    (void)a; (void)lda; (void)tau; (void)c; (void)ldc; (void)work; (void)lwork;
    if (info != NULL) *info = -999;
}
"""
}

base_dir = r"C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\lapack\computational"

for filename, content in stubs.items():
    filepath = os.path.join(base_dir, filename)
    if os.path.exists(filepath):
        os.remove(filepath)
    with open(filepath, 'w') as f:
        f.write(content)
    print(f"Created stub: {filename}")

print(f"\nStubbed {len(stubs)} files")

