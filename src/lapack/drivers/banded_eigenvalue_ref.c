/* banded_eigenvalue_ref.c - Banded Generalized Symmetric Eigenvalue Stubs
 *
 * xSBGV/xHBGV families: generalized symmetric/Hermitian banded eigenproblems.
 * These are stub implementations (info=0).
 *
 * Standard banded eigenvalue (xSBEV, xHBEV, and their x/d variants) are
 * implemented in sbev_ref.c and ssbevr_ref.c — do NOT define them here.
 */

#include <string.h>

/* ============================================================================
 * SSBGV / DSBGV - Real symmetric banded generalized eigenvalue (A*z = lambda*B*z)
 * ============================================================================ */

void ssbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb, float *w,
            float *z, int *ldz, float *work, int *info) {
    *info = 0;
}

void dsbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb, int *ldbb, double *w,
            double *z, int *ldz, double *work, int *info) {
    *info = 0;
}

/* CHBGV / ZHBGV - Complex Hermitian banded generalized eigenvalue */
void chbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab, float _Complex *bb,
            int *ldbb, float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork, int *info) {
    *info = 0;
}

void zhbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab, double _Complex *bb,
            int *ldbb, double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork, int *info) {
    *info = 0;
}

/* ============================================================================
 * SSBGVX / DSBGVX - Expert driver for generalized banded symmetric eigenvalue
 * ============================================================================ */

void ssbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb,
             float *q, int *ldq, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z,
             int *ldz, float *work, int *iwork, int *ifail, int *info) {
    *info = 0;
}

void dsbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb,
             int *ldbb, double *q, int *ldq, double *vl, double *vu, int *il, int *iu, double *abstol, int *m,
             double *w, double *z, int *ldz, double *work, int *iwork, int *ifail, int *info) {
    *info = 0;
}

void chbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab,
             float _Complex *bb, int *ldbb, float _Complex *q, int *ldq, float *vl, float *vu, int *il, int *iu,
             float *abstol, int *m, float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork,
             int *iwork, int *ifail, int *info) {
    *info = 0;
}

void zhbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab,
             double _Complex *bb, int *ldbb, double _Complex *q, int *ldq, double *vl, double *vu, int *il, int *iu,
             double *abstol, int *m, double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork,
             int *iwork, int *ifail, int *info) {
    *info = 0;
}

/* ============================================================================
 * SSBGVD / DSBGVD - Divide-and-conquer generalized banded symmetric eigenvalue
 * ============================================================================ */

void ssbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb, float *w,
             float *z, int *ldz, float *work, int *lwork, int *iwork, int *liwork, int *info) {
    *info = 0;
}

void dsbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb, int *ldbb, double *w,
             double *z, int *ldz, double *work, int *lwork, int *iwork, int *liwork, int *info) {
    *info = 0;
}

void chbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab, float _Complex *bb,
             int *ldbb, float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork,
             int *lrwork, int *iwork, int *liwork, int *info) {
    *info = 0;
}

void zhbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab, double _Complex *bb,
             int *ldbb, double *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork,
             int *lrwork, int *iwork, int *liwork, int *info) {
    *info = 0;
}
