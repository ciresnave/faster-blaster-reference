"""Create stub implementations for corrupted files"""
import os

stubs = {
    "dstev.c": """/* dstev - Symmetric tridiagonal eigenvalue problem (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void dstev_(char *jobz, int *n, double *d, double *e, double *z,
                          int *ldz, double *work, int *info) {
    (void)jobz; (void)n; (void)d; (void)e; (void)z; (void)ldz; (void)work;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}
""",
    "dsprfs.c": """/* dsprfs - Refine solution for packed symmetric system (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void dsprfs_(char *uplo, int *n, int *nrhs, double *ap,
                           double *afp, int *ipiv, double *b, int *ldb,
                           double *x, int *ldx, double *ferr, double *berr,
                           double *work, int *iwork, int *info) {
    (void)uplo; (void)n; (void)nrhs; (void)ap; (void)afp; (void)ipiv;
    (void)b; (void)ldb; (void)x; (void)ldx; (void)ferr; (void)berr;
    (void)work; (void)iwork;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}
""",
    "dtrord.c": """/* dtrord - Reorder Schur factorization (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void dtrord_(char *compq, int *select, int *n, double *t, int *ldt,
                           double *q, int *ldq, double *wr, double *wi,
                           int *m, double *work, int *info) {
    (void)compq; (void)select; (void)n; (void)t; (void)ldt;
    (void)q; (void)ldq; (void)wr; (void)wi; (void)m; (void)work;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}
""",
    "dsptrs.c": """/* dsptrs - Solve symmetric packed system using factorization */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void dsptrs_(char *uplo, int *n, int *nrhs, double *ap,
                           int *ipiv, double *b, int *ldb, int *info) {
    (void)uplo; (void)n; (void)nrhs; (void)ap; (void)ipiv; (void)b; (void)ldb;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}
""",
    "dsytrs.c": """/* dsytrs - Solve symmetric system using factorization */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void dsytrs_(char *uplo, int *n, int *nrhs, double *a, int *lda,
                           int *ipiv, double *b, int *ldb, int *info) {
    (void)uplo; (void)n; (void)nrhs; (void)a; (void)lda; (void)ipiv; (void)b; (void)ldb;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}
"""
}

base_dir = r"C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\lapack\computational"

for filename, content in stubs.items():
    filepath = os.path.join(base_dir, filename)
    with open(filepath, 'w') as f:
        f.write(content)
    print(f"Created stub: {filename}")

print(f"\nStubbed {len(stubs)} corrupted files")

