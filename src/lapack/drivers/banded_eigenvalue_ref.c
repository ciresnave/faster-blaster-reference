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

/* chbgv: no-underscore C alias for Fortran-convention chbgv_ */
void chbgv(char *jobz, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab, float _Complex *bb,
            int *ldbb, float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork, int *info) {
    chbgv_(jobz, uplo, n, ka, kb, ab, ldab, bb, ldbb, w, z, ldz, work, rwork, info);
}

/* chbgvd: no-underscore C alias for Fortran-convention chbgvd_ */
void chbgvd(char *jobz, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab, float _Complex *bb,
             int *ldbb, float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork,
             int *lrwork, int *iwork, int *liwork, int *info) {
    chbgvd_(jobz, uplo, n, ka, kb, ab, ldab, bb, ldbb, w, z, ldz, work, lwork, rwork, lrwork, iwork, liwork, info);
}

/* chbgvx: no-underscore C alias for Fortran-convention chbgvx_ */
void chbgvx(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab,
             float _Complex *bb, int *ldbb, float _Complex *q, int *ldq, float *vl, float *vu, int *il, int *iu,
             float *abstol, int *m, float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork,
             int *iwork, int *ifail, int *info) {
    chbgvx_(jobz, range, uplo, n, ka, kb, ab, ldab, bb, ldbb, q, ldq, vl, vu, il, iu, abstol, m, w, z, ldz, work, rwork, iwork, ifail, info);
}

/* dsbgv: no-underscore C alias for Fortran-convention dsbgv_ */
void dsbgv(char *jobz, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb, int *ldbb, double *w,
            double *z, int *ldz, double *work, int *info) {
    dsbgv_(jobz, uplo, n, ka, kb, ab, ldab, bb, ldbb, w, z, ldz, work, info);
}

/* dsbgvd: no-underscore C alias for Fortran-convention dsbgvd_ */
void dsbgvd(char *jobz, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb, int *ldbb, double *w,
             double *z, int *ldz, double *work, int *lwork, int *iwork, int *liwork, int *info) {
    dsbgvd_(jobz, uplo, n, ka, kb, ab, ldab, bb, ldbb, w, z, ldz, work, lwork, iwork, liwork, info);
}

/* dsbgvx: no-underscore C alias for Fortran-convention dsbgvx_ */
void dsbgvx(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb,
             int *ldbb, double *q, int *ldq, double *vl, double *vu, int *il, int *iu, double *abstol, int *m,
             double *w, double *z, int *ldz, double *work, int *iwork, int *ifail, int *info) {
    dsbgvx_(jobz, range, uplo, n, ka, kb, ab, ldab, bb, ldbb, q, ldq, vl, vu, il, iu, abstol, m, w, z, ldz, work, iwork, ifail, info);
}

/* ssbgv: no-underscore C alias for Fortran-convention ssbgv_ */
void ssbgv(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb, float *w,
            float *z, int *ldz, float *work, int *info) {
    ssbgv_(jobz, uplo, n, ka, kb, ab, ldab, bb, ldbb, w, z, ldz, work, info);
}

/* ssbgvd: no-underscore C alias for Fortran-convention ssbgvd_ */
void ssbgvd(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb, float *w,
             float *z, int *ldz, float *work, int *lwork, int *iwork, int *liwork, int *info) {
    ssbgvd_(jobz, uplo, n, ka, kb, ab, ldab, bb, ldbb, w, z, ldz, work, lwork, iwork, liwork, info);
}

/* ssbgvx: no-underscore C alias for Fortran-convention ssbgvx_ */
void ssbgvx(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb,
             float *q, int *ldq, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z,
             int *ldz, float *work, int *iwork, int *ifail, int *info) {
    ssbgvx_(jobz, range, uplo, n, ka, kb, ab, ldab, bb, ldbb, q, ldq, vl, vu, il, iu, abstol, m, w, z, ldz, work, iwork, ifail, info);
}

/* zhbgv: no-underscore C alias for Fortran-convention zhbgv_ */
void zhbgv(char *jobz, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab, double _Complex *bb,
            int *ldbb, double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork, int *info) {
    zhbgv_(jobz, uplo, n, ka, kb, ab, ldab, bb, ldbb, w, z, ldz, work, rwork, info);
}

/* zhbgvd: no-underscore C alias for Fortran-convention zhbgvd_ */
void zhbgvd(char *jobz, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab, double _Complex *bb,
             int *ldbb, double *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork,
             int *lrwork, int *iwork, int *liwork, int *info) {
    zhbgvd_(jobz, uplo, n, ka, kb, ab, ldab, bb, ldbb, w, z, ldz, work, lwork, rwork, lrwork, iwork, liwork, info);
}

/* zhbgvx: no-underscore C alias for Fortran-convention zhbgvx_ */
void zhbgvx(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab,
             double _Complex *bb, int *ldbb, double _Complex *q, int *ldq, double *vl, double *vu, int *il, int *iu,
             double *abstol, int *m, double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork,
             int *iwork, int *ifail, int *info) {
    zhbgvx_(jobz, range, uplo, n, ka, kb, ab, ldab, bb, ldbb, q, ldq, vl, vu, il, iu, abstol, m, w, z, ldz, work, rwork, iwork, ifail, info);
}
