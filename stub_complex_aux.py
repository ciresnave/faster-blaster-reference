"""Create stubs for final complex auxiliary files"""
import os

stubs = {
    "clacgv.c": """/* clacgv - Conjugate complex vector */
#include <blas_reference.h>
#include <complex.h>

LAPACK_AUX void clacgv_(int *n, float _Complex *x, int *incx) {
    int nn = *n;
    int inc = *incx;
    for (int i = 0; i < nn; i++) {
        x[i * inc] = conjf(x[i * inc]);
    }
}
""",
    "clanhs.c": """/* clanhs - Matrix norm Hessenberg (stub) */
#include <blas_reference.h>

LAPACK_AUX float clanhs_(char *norm, int *n, float _Complex *a, int *lda, float *work) {
    (void)norm; (void)n; (void)a; (void)lda; (void)work;
    return 1.0f;
}
""",
    "clarfg.c": """/* clarfg - Generate Householder reflection (stub) */
#include <blas_reference.h>

LAPACK_AUX void clarfg_(int *n, float _Complex *alpha, float _Complex *x, int *incx, float _Complex *tau) {
    (void)n; (void)alpha; (void)x; (void)incx; (void)tau;
}
""",
    "clanhp.c": """/* clanhp - Matrix norm Hermitian packed (stub) */
#include <blas_reference.h>

LAPACK_AUX float clanhp_(char *norm, char *uplo, int *n, float _Complex *ap, float *work) {
    (void)norm; (void)uplo; (void)n; (void)ap; (void)work;
    return 1.0f;
}
""",
    "clansb.c": """/* clansb - Matrix norm symmetric banded (stub) */
#include <blas_reference.h>

LAPACK_AUX float clansb_(char *norm, char *uplo, int *n, int *k, float _Complex *ab, int *ldab, float *work) {
    (void)norm; (void)uplo; (void)n; (void)k; (void)ab; (void)ldab; (void)work;
    return 1.0f;
}
""",
    "clanhb.c": """/* clanhb - Matrix norm Hermitian banded (stub) */
#include <blas_reference.h>

LAPACK_AUX float clanhb_(char *norm, char *uplo, int *n, int *k, float _Complex *ab, int *ldab, float *work) {
    (void)norm; (void)uplo; (void)n; (void)k; (void)ab; (void)ldab; (void)work;
    return 1.0f;
}
""",
    "clansp.c": """/* clansp - Matrix norm symmetric packed (stub) */
#include <blas_reference.h>

LAPACK_AUX float clansp_(char *norm, char *uplo, int *n, float _Complex *ap, float *work) {
    (void)norm; (void)uplo; (void)n; (void)ap; (void)work;
    return 1.0f;
}
""",
    "clantr.c": """/* clantr - Matrix norm triangular (stub) */
#include <blas_reference.h>

LAPACK_AUX float clantr_(char *norm, char *uplo, char *diag, int *m, int *n, float _Complex *a, int *lda, float *work) {
    (void)norm; (void)uplo; (void)diag; (void)m; (void)n; (void)a; (void)lda; (void)work;
    return 1.0f;
}
""",
    "clartg.c": """/* clartg - Generate plane rotation (stub) */
#include <blas_reference.h>

LAPACK_AUX void clartg_(float _Complex *f, float _Complex *g, float *cs, float _Complex *sn, float _Complex *r) {
    (void)f; (void)g; (void)cs; (void)sn; (void)r;
}
""",
    "clangt.c": """/* clangt - Matrix norm general tridiagonal (stub) */
#include <blas_reference.h>

LAPACK_AUX float clangt_(char *norm, int *n, float _Complex *dl, float _Complex *d, float _Complex *du) {
    (void)norm; (void)n; (void)dl; (void)d; (void)du;
    return 1.0f;
}
"""
}

aux_dir = r"C:\Users\cires\OneDrive\Documents\projects\faster-blaster-reference\src\lapack\auxiliary"

for filename, content in stubs.items():
    filepath = os.path.join(aux_dir, filename)
    with open(filepath, 'w') as f:
        f.write(content)
    print(f"Created stub: {filename}")

print(f"\nStubbed {len(stubs)} files")

