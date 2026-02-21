"""Stub final problematic files"""
import os

stubs = {
    "strord.c": """/* strord - Reorder Schur factorization (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void strord_(char *compq, int *select, int *n, float *t, int *ldt,
                           float *q, int *ldq, float *wr, float *wi,
                           int *m, float *work, int *info) {
    (void)compq; (void)select; (void)n; (void)t; (void)ldt;
    (void)q; (void)ldq; (void)wr; (void)wi; (void)m; (void)work;
    if (info != NULL) *info = -999;
}
""",
    "zgbtrf.c": """/* zgbtrf - Banded LU factorization complex double (stub) */
#include <blas_reference.h>
#include <stddef.h>
#include <complex.h>

LAPACK_KERNEL void zgbtrf_(int *m, int *n, int *kl, int *ku, double _Complex *ab,
                           int *ldab, int *ipiv, int *info) {
    (void)m; (void)n; (void)kl; (void)ku; (void)ab; (void)ldab; (void)ipiv;
    if (info != NULL) *info = -999;
}
""",
    "strtrs.c": """/* strtrs - Triangular solve (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void strtrs_(char *uplo, char *trans, char *diag, int *n, int *nrhs,
                           float *a, int *lda, float *b, int *ldb, int *info) {
    (void)uplo; (void)trans; (void)diag; (void)n; (void)nrhs;
    (void)a; (void)lda; (void)b; (void)ldb;
    if (info != NULL) *info = -999;
}
""",
    "ssytrs.c": """/* ssytrs - Solve symmetric system (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void ssytrs_(char *uplo, int *n, int *nrhs, float *a, int *lda,
                           int *ipiv, float *b, int *ldb, int *info) {
    (void)uplo; (void)n; (void)nrhs; (void)a; (void)lda; (void)ipiv; (void)b; (void)ldb;
    if (info != NULL) *info = -999;
}
""",
    "ssytrf.c": """/* ssytrf - Symmetric factorization (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void ssytrf_(char *uplo, int *n, float *a, int *lda,
                           int *ipiv, float *work, int *lwork, int *info) {
    (void)uplo; (void)n; (void)a; (void)lda; (void)ipiv; (void)work; (void)lwork;
    if (info != NULL) *info = -999;
}
""",
    "ssyev.c": """/* ssyev - Symmetric eigenvalue problem (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void ssyev_(char *jobz, char *uplo, int *n, float *a, int *lda,
                          float *w, float *work, int *lwork, int *info) {
    (void)jobz; (void)uplo; (void)n; (void)a; (void)lda; (void)w;
    (void)work; (void)lwork;
    if (info != NULL) *info = -999;
}
""",
    "ssytrd.c": """/* ssytrd - Symmetric tridiagonal reduction (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void ssytrd_(char *uplo, int *n, float *a, int *lda, float *d,
                           float *e, float *tau, float *work, int *lwork, int *info) {
    (void)uplo; (void)n; (void)a; (void)lda; (void)d; (void)e;
    (void)tau; (void)work; (void)lwork;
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

