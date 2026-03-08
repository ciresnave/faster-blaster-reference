/**
 * @file lapack_computational_cblas_wrappers.c
 * @brief cblas_* wrappers for faster-blaster-reference DLL — computational operations.
 *
 * Auto-generated: each wrapper adds int layout (ignored, col-major assumed),
 * converts CBLAS int enum params to char for the _ref implementation,
 * and casts complex pointer types appropriately.
 */

#include "complex_math_builtins.h"
#include "lapack_cblas_wrappers.h"
#include "lapack_forward_decls.h"
#include <stdlib.h>

static inline char fb_uplo_c(int u)  { return (u == 122) ? 'L' : 'U'; }
static inline char fb_trans_c(int t) { return (t == 112) ? 'T' : (t == 113) ? 'C' : 'N'; }
static inline char fb_side_c(int s)  { return (s == 142) ? 'R' : 'L'; }
static inline char fb_diag_c(int d)  { return (d == 132) ? 'U' : 'N'; }
/* Helper macros for _ref functions that take const char * instead of char */
#define fb_uplo_p(u)   (&(char){fb_uplo_c(u)})
#define fb_trans_p(t)  (&(char){fb_trans_c(t)})
#define fb_side_p(s)   (&(char){fb_side_c(s)})
#define fb_diag_p(d)   (&(char){fb_diag_c(d)})


/* === Forward declarations === */
int cunmbr_ref(char vect, char side, char trans, int m, int n, int k, const float_complex *a, int lda, const float_complex *tau, float_complex *c, int ldc, float_complex *work, int lwork, int *info);
int dbdsqr_ref(char uplo, int n, int ncvt, int nru, int ncc, double *d, double *e, double *vt, int ldvt, double *u, int ldu, double *c, int ldc, double *work, int *info);
int dormbr_ref(char vect, char side, char trans, int m, int n, int k, const double *a, int lda, const double *tau, double *c, int ldc, double *work, int lwork, int *info);
int dstebz_ref(char range, char order, int n, double vl, double vu, int il, int iu, double abstol, const double *d, const double *e, int *m, int *nsplit, double *w, int *iblock, int *isplit, double *work, int *iwork, int *info);
int dstein_ref(int n, const double *d, const double *e, int m, const double *w, const int *iblock, const int *isplit, double *z, int ldz, double *work, int *iwork, int *ifail, int *info);
int sbdsqr_ref(char uplo, int n, int ncvt, int nru, int ncc, float *d, float *e, float *vt, int ldvt, float *u, int ldu, float *c, int ldc, float *work, int *info);
int sstebz_ref(char range, char order, int n, float vl, float vu, int il, int iu, float abstol, const float *d, const float *e, int *m, int *nsplit, float *w, int *iblock, int *isplit, float *work, int *iwork, int *info);
int sstein_ref(int n, const float *d, const float *e, int m, const float *w, const int *iblock, const int *isplit, float *z, int ldz, float *work, int *iwork, int *ifail, int *info);
int zunmbr_ref(char vect, char side, char trans, int m, int n, int k, const double_complex *a, int lda, const double_complex *tau, double_complex *c, int ldc, double_complex *work, int lwork, int *info);

/* === Wrappers === */

FBR_EXPORT int cblas_cunmbr(int layout, char vect, int side, int trans, int m, int n, int k, const float_complex *a, int lda, const float_complex *tau, float_complex *c, int ldc, float_complex *work, int lwork, int *info) {
    (void)layout;
    return cunmbr_ref(vect, fb_side_c(side), fb_trans_c(trans), m, n, k, (const float _Complex *)a, lda, (const float _Complex *)tau, (float _Complex *)c, ldc, (float _Complex *)work, lwork, info);
}

FBR_EXPORT int cblas_dbdsqr(int layout, int uplo, int n, int ncvt, int nru, int ncc, double *d, double *e, double *vt, int ldvt, double *u, int ldu, double *c, int ldc, double *work, int *info) {
    (void)layout;
    return dbdsqr_ref(fb_uplo_c(uplo), n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, work, info);
}

FBR_EXPORT int cblas_dormbr(int layout, char vect, int side, int trans, int m, int n, int k, const double *a, int lda, const double *tau, double *c, int ldc, double *work, int lwork, int *info) {
    (void)layout;
    return dormbr_ref(vect, fb_side_c(side), fb_trans_c(trans), m, n, k, a, lda, tau, c, ldc, work, lwork, info);
}

FBR_EXPORT int cblas_dstebz(int layout, char range, char order, int n, double vl, double vu, int il, int iu, double abstol, const double *d, const double *e, int *m, int *nsplit, double *w, int *iblock, int *isplit, double *work, int *iwork, int *info) {
    (void)layout;
    return dstebz_ref(range, order, n, vl, vu, il, iu, abstol, d, e, m, nsplit, w, iblock, isplit, work, iwork, info);
}

FBR_EXPORT int cblas_dstein(int layout, int n, const double *d, const double *e, int m, const double *w, const int *iblock, const int *isplit, double *z, int ldz, double *work, int *iwork, int *ifail, int *info) {
    (void)layout;
    return dstein_ref(n, d, e, m, w, iblock, isplit, z, ldz, work, iwork, ifail, info);
}

FBR_EXPORT int cblas_sbdsqr(int layout, int uplo, int n, int ncvt, int nru, int ncc, float *d, float *e, float *vt, int ldvt, float *u, int ldu, float *c, int ldc, float *work, int *info) {
    (void)layout;
    return sbdsqr_ref(fb_uplo_c(uplo), n, ncvt, nru, ncc, d, e, vt, ldvt, u, ldu, c, ldc, work, info);
}

FBR_EXPORT int cblas_sstebz(int layout, char range, char order, int n, float vl, float vu, int il, int iu, float abstol, const float *d, const float *e, int *m, int *nsplit, float *w, int *iblock, int *isplit, float *work, int *iwork, int *info) {
    (void)layout;
    return sstebz_ref(range, order, n, vl, vu, il, iu, abstol, d, e, m, nsplit, w, iblock, isplit, work, iwork, info);
}

FBR_EXPORT int cblas_sstein(int layout, int n, const float *d, const float *e, int m, const float *w, const int *iblock, const int *isplit, float *z, int ldz, float *work, int *iwork, int *ifail, int *info) {
    (void)layout;
    return sstein_ref(n, d, e, m, w, iblock, isplit, z, ldz, work, iwork, ifail, info);
}

FBR_EXPORT int cblas_zunmbr(int layout, char vect, int side, int trans, int m, int n, int k, const double_complex *a, int lda, const double_complex *tau, double_complex *c, int ldc, double_complex *work, int lwork, int *info) {
    (void)layout;
    return zunmbr_ref(vect, fb_side_c(side), fb_trans_c(trans), m, n, k, (const double _Complex *)a, lda, (const double _Complex *)tau, (double _Complex *)c, ldc, (double _Complex *)work, lwork, info);
}
