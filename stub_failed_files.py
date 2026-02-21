"""Create stubs for all remaining failed files"""
import os

stubs = {
    "sgetrf.c": """/* sgetrf - LU factorization (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void sgetrf_(int *m, int *n, float *a, int *lda,
                           int *ipiv, int *info) {
    (void)m; (void)n; (void)a; (void)lda; (void)ipiv;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}
""",
    "sgerqf.c": """/* sgerqf - RQ factorization (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void sgerqf_(int *m, int *n, float *a, int *lda, float *tau,
                           float *work, int *lwork, int *info) {
    (void)m; (void)n; (void)a; (void)lda; (void)tau; (void)work; (void)lwork;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}
""",
    "sgesvd.c": """/* sgesvd - Singular value decomposition (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void sgesvd_(char *jobu, char *jobvt, int *m, int *n, float *a, int *lda,
                           float *s, float *u, int *ldu, float *vt, int *ldvt,
                           float *work, int *lwork, int *info) {
    (void)jobu; (void)jobvt; (void)m; (void)n; (void)a; (void)lda;
    (void)s; (void)u; (void)ldu; (void)vt; (void)ldvt; (void)work; (void)lwork;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}
""",
    "sgbsv.c": """/* sgbsv - General banded system solver (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void sgbsv_(int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab,
                          int *ipiv, float *b, int *ldb, int *info) {
    (void)n; (void)kl; (void)ku; (void)nrhs; (void)ab; (void)ldab;
    (void)ipiv; (void)b; (void)ldb;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}
""",
    "sgtsvx.c": """/* sgtsvx - Tridiagonal system solver with refinement (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void sgtsvx_(char *fact, char *trans, int *n, int *nrhs,
                           float *dl, float *d, float *du, float *dlf,
                           float *df, float *duf, float *du2, int *ipiv,
                           float *b, int *ldb, float *x, int *ldx,
                           float *rcond, float *ferr, float *berr,
                           float *work, int *iwork, int *info) {
    (void)fact; (void)trans; (void)n; (void)nrhs; (void)dl; (void)d;
    (void)du; (void)dlf; (void)df; (void)duf; (void)du2; (void)ipiv;
    (void)b; (void)ldb; (void)x; (void)ldx; (void)rcond; (void)ferr;
    (void)berr; (void)work; (void)iwork;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}
""",
    "sgees.c": """/* sgees - Schur decomposition (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void sgees_(char *jobvs, char *sort, void *select, int *n,
                          float *a, int *lda, int *sdim, float *wr, float *wi,
                          float *vs, int *ldvs, float *work, int *lwork,
                          int *bwork, int *info) {
    (void)jobvs; (void)sort; (void)select; (void)n; (void)a; (void)lda;
    (void)sdim; (void)wr; (void)wi; (void)vs; (void)ldvs; (void)work;
    (void)lwork; (void)bwork;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}
""",
    "dsyev.c": """/* dsyev - Symmetric eigenvalue problem (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void dsyev_(char *jobz, char *uplo, int *n, double *a, int *lda,
                          double *w, double *work, int *lwork, int *info) {
    (void)jobz; (void)uplo; (void)n; (void)a; (void)lda; (void)w;
    (void)work; (void)lwork;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}
""",
    "dsytrd.c": """/* dsytrd - Symmetric tridiagonal reduction (stub) */
#include <blas_reference.h>
#include <stddef.h>

LAPACK_KERNEL void dsytrd_(char *uplo, int *n, double *a, int *lda, double *d,
                           double *e, double *tau, double *work, int *lwork, int *info) {
    (void)uplo; (void)n; (void)a; (void)lda; (void)d; (void)e;
    (void)tau; (void)work; (void)lwork;
    if (info != NULL) *info = -999;  /* Not yet implemented */
}
"""
}

base_dir = r"C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\lapack\computational"

for filename, content in stubs.items():
    filepath = os.path.join(base_dir, filename)
    # Remove first if exists
    if os.path.exists(filepath):
        os.remove(filepath)
    with open(filepath, 'w') as f:
        f.write(content)
    print(f"Created stub: {filename}")

print(f"\nStubbed {len(stubs)} files")

