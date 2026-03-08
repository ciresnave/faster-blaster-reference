/**
 * @file lapack_eigenvalue_cblas_wrappers.c
 * @brief cblas_* wrappers for faster-blaster-reference DLL — eigenvalue operations.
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
void cteqr_ref(char compz, int n, float *d, float *e, float _Complex *z, int ldz, float _Complex *work, int *info);
int cunmtr_ref(char side, char uplo, char trans, int m, int n, float _Complex *a, int lda, const float _Complex *tau, float _Complex *c, int ldc, float _Complex *work, int lwork, int *info);
int dormtr_ref(char side, char uplo, char trans, int m, int n, double *a, int lda, const double *tau, double *c, int ldc, double *work, int lwork, int *info);
void dteqr_ref(char compz, int n, double *d, double *e, double *z, int ldz, double *work, int *info);
int sormtr_ref(char side, char uplo, char trans, int m, int n, float *a, int lda, const float *tau, float *c, int ldc, float *work, int lwork, int *info);
void steqr_ref(char compz, int n, float *d, float *e, float *z, int ldz, float *work, int *info);
void zteqr_ref(char compz, int n, double *d, double *e, double _Complex *z, int ldz, double _Complex *work, int *info);
int zunmtr_ref(char side, char uplo, char trans, int m, int n, double _Complex *a, int lda, const double _Complex *tau, double _Complex *c, int ldc, double _Complex *work, int lwork, int *info);

/* === Wrappers === */

FBR_EXPORT void cblas_cteqr(int layout, char compz, int n, float *d, float *e, float_complex *z, int ldz, float_complex *work, int *info) {
    (void)layout;
    cteqr_ref(compz, n, d, e, z, ldz, work, info);
}

FBR_EXPORT int cblas_cunmtr(int layout, int side, int uplo, int trans, int m, int n, float_complex *a, int lda, const float_complex *tau, float_complex *c, int ldc, float_complex *work, int lwork, int *info) {
    (void)layout;
    return cunmtr_ref(fb_side_c(side), fb_uplo_c(uplo), fb_trans_c(trans), m, n, a, lda, tau, c, ldc, work, lwork, info);
}

FBR_EXPORT int cblas_dormtr(int layout, int side, int uplo, int trans, int m, int n, double *a, int lda, const double *tau, double *c, int ldc, double *work, int lwork, int *info) {
    (void)layout;
    return dormtr_ref(fb_side_c(side), fb_uplo_c(uplo), fb_trans_c(trans), m, n, a, lda, tau, c, ldc, work, lwork, info);
}

FBR_EXPORT void cblas_dteqr(int layout, char compz, int n, double *d, double *e, double *z, int ldz, double *work, int *info) {
    (void)layout;
    dteqr_ref(compz, n, d, e, z, ldz, work, info);
}

FBR_EXPORT int cblas_sormtr(int layout, int side, int uplo, int trans, int m, int n, float *a, int lda, const float *tau, float *c, int ldc, float *work, int lwork, int *info) {
    (void)layout;
    return sormtr_ref(fb_side_c(side), fb_uplo_c(uplo), fb_trans_c(trans), m, n, a, lda, tau, c, ldc, work, lwork, info);
}

FBR_EXPORT void cblas_steqr(int layout, char compz, int n, float *d, float *e, float *z, int ldz, float *work, int *info) {
    (void)layout;
    steqr_ref(compz, n, d, e, z, ldz, work, info);
}

FBR_EXPORT void cblas_zteqr(int layout, char compz, int n, double *d, double *e, double_complex *z, int ldz, double_complex *work, int *info) {
    (void)layout;
    zteqr_ref(compz, n, d, e, z, ldz, work, info);
}

FBR_EXPORT int cblas_zunmtr(int layout, int side, int uplo, int trans, int m, int n, double_complex *a, int lda, const double_complex *tau, double_complex *c, int ldc, double_complex *work, int lwork, int *info) {
    (void)layout;
    return zunmtr_ref(fb_side_c(side), fb_uplo_c(uplo), fb_trans_c(trans), m, n, a, lda, tau, c, ldc, work, lwork, info);
}
