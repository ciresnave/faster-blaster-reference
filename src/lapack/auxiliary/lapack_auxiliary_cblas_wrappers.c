/**
 * @file lapack_auxiliary_cblas_wrappers.c
 * @brief cblas_* wrappers for faster-blaster-reference DLL — auxiliary operations.
 *
 * Auto-generated: each wrapper adds int layout (ignored, col-major assumed),
 * converts CBLAS int enum params to char for the _ref implementation,
 * and casts complex pointer types appropriately.
 */

#include "blas_attributes.h"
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
LAPACK_AUX void cbcon_ref(int n, const float *scale, int m, float *cond);
LAPACK_AUX float_complex cconst_ref(char name);
float clange_ref(char norm, int m, int n, const float _Complex *A, int lda);
float clanhe_ref(const char *norm, const char *uplo, int n, const float _Complex *a, int lda);
void clarf_ref(char side, char trans, int m, int n, const float _Complex *v, int incv, float _Complex tau, float _Complex *c, int ldc);
void clarfg_ref(int n, float _Complex *alpha, float _Complex *x, int incx, float _Complex *tau);
void clarft_ref(char direct, char storev, int n, int k, const float _Complex *v, int ldv, const float _Complex *tau, float _Complex *t, int ldt);
double dlange_ref(char norm, int m, int n, const double *A, int lda);
double dlansy_ref(const char *norm, const char *uplo, int n, const double *a, int lda);
void dlarf_ref(char side, char trans, int m, int n, const double *v, int incv, double tau, double *c, int ldc);
void dlarfg_ref(int n, double *alpha, double *x, int incx, double *tau);
void dlarft_ref(char direct, char storev, int n, int k, const double *v, int ldv, const double *tau, double *t, int ldt);
float slange_ref(char norm, int m, int n, const float *A, int lda);
float slansy_ref(const char *norm, const char *uplo, int n, const float *a, int lda);
void slarf_ref(char side, char trans, int m, int n, const float *v, int incv, float tau, float *c, int ldc);
void slarfg_ref(int n, float *alpha, float *x, int incx, float *tau);
void slarft_ref(char direct, char storev, int n, int k, const float *v, int ldv, const float *tau, float *t, int ldt);
double zlange_ref(char norm, int m, int n, const double _Complex *A, int lda);
double zlanhe_ref(const char *norm, const char *uplo, int n, const double _Complex *a, int lda);
void zlarf_ref(char side, char trans, int m, int n, const double _Complex *v, int incv, double _Complex tau, double _Complex *c, int ldc);
void zlarfg_ref(int n, double _Complex *alpha, double _Complex *x, int incx, double _Complex *tau);
void zlarft_ref(char direct, char storev, int n, int k, const double _Complex *v, int ldv, const double _Complex *tau, double _Complex *t, int ldt);

/* === Wrappers === */

FBR_EXPORT void cblas_cbcon(int layout, int n, const float *scale, int m, float *cond) {
    (void)layout;
    return cbcon_ref(n, scale, m, cond);
}

FBR_EXPORT float_complex cblas_cconst(int layout, char name) {
    (void)layout;
    return cconst_ref(name);
}

FBR_EXPORT float cblas_clange(int layout, char norm, int m, int n, const float_complex *A, int lda) {
    (void)layout;
    return clange_ref(norm, m, n, A, lda);
}

FBR_EXPORT float cblas_clanhe(int layout, char norm, int uplo, int n, const float_complex *a, int lda) {
    (void)layout;
    return clanhe_ref(&norm, fb_uplo_p(uplo),  n,  a,  lda);
}

FBR_EXPORT void cblas_clarf(int layout, int side, int trans, int m, int n, const float_complex *v, int incv, float_complex tau, float_complex *c, int ldc) {
    (void)layout;
    clarf_ref(fb_side_c(side), fb_trans_c(trans), m, n, v, incv, tau, c, ldc);
}

FBR_EXPORT void cblas_clarfg(int layout, int n, float_complex *alpha, float_complex *x, int incx, float_complex *tau) {
    (void)layout;
    clarfg_ref(n, alpha, x, incx, tau);
}

FBR_EXPORT void cblas_clarft(int layout, char direct, char storev, int n, int k, const float_complex *v, int ldv, const float_complex *tau, float_complex *t, int ldt) {
    (void)layout;
    clarft_ref(direct, storev, n, k, v, ldv, tau, t, ldt);
}

FBR_EXPORT double cblas_dlange(int layout, char norm, int m, int n, const double *A, int lda) {
    (void)layout;
    return dlange_ref(norm, m, n, A, lda);
}

FBR_EXPORT double cblas_dlansy(int layout, char norm, int uplo, int n, const double *a, int lda) {
    (void)layout;
    return dlansy_ref(&norm, fb_uplo_p(uplo),  n,  a,  lda);
}

FBR_EXPORT void cblas_dlarf(int layout, int side, int trans, int m, int n, const double *v, int incv, double tau, double *c, int ldc) {
    (void)layout;
    dlarf_ref(fb_side_c(side), fb_trans_c(trans), m, n, v, incv, tau, c, ldc);
}

FBR_EXPORT void cblas_dlarfg(int layout, int n, double *alpha, double *x, int incx, double *tau) {
    (void)layout;
    dlarfg_ref(n, alpha, x, incx, tau);
}

FBR_EXPORT void cblas_dlarft(int layout, char direct, char storev, int n, int k, const double *v, int ldv, const double *tau, double *t, int ldt) {
    (void)layout;
    dlarft_ref(direct, storev, n, k, v, ldv, tau, t, ldt);
}

FBR_EXPORT float cblas_slange(int layout, char norm, int m, int n, const float *A, int lda) {
    (void)layout;
    return slange_ref(norm, m, n, A, lda);
}

FBR_EXPORT float cblas_slansy(int layout, char norm, int uplo, int n, const float *a, int lda) {
    (void)layout;
    return slansy_ref(&norm, fb_uplo_p(uplo),  n,  a,  lda);
}

FBR_EXPORT void cblas_slarf(int layout, int side, int trans, int m, int n, const float *v, int incv, float tau, float *c, int ldc) {
    (void)layout;
    slarf_ref(fb_side_c(side), fb_trans_c(trans), m, n, v, incv, tau, c, ldc);
}

FBR_EXPORT void cblas_slarfg(int layout, int n, float *alpha, float *x, int incx, float *tau) {
    (void)layout;
    slarfg_ref(n, alpha, x, incx, tau);
}

FBR_EXPORT void cblas_slarft(int layout, char direct, char storev, int n, int k, const float *v, int ldv, const float *tau, float *t, int ldt) {
    (void)layout;
    slarft_ref(direct, storev, n, k, v, ldv, tau, t, ldt);
}

FBR_EXPORT double cblas_zlange(int layout, char norm, int m, int n, const double_complex *A, int lda) {
    (void)layout;
    return zlange_ref(norm, m, n, A, lda);
}

FBR_EXPORT double cblas_zlanhe(int layout, char norm, int uplo, int n, const double_complex *a, int lda) {
    (void)layout;
    return zlanhe_ref(&norm, fb_uplo_p(uplo),  n,  a,  lda);
}

FBR_EXPORT void cblas_zlarf(int layout, int side, int trans, int m, int n, const double_complex *v, int incv, double_complex tau, double_complex *c, int ldc) {
    (void)layout;
    zlarf_ref(fb_side_c(side), fb_trans_c(trans), m, n, v, incv, tau, c, ldc);
}

FBR_EXPORT void cblas_zlarfg(int layout, int n, double_complex *alpha, double_complex *x, int incx, double_complex *tau) {
    (void)layout;
    zlarfg_ref(n, alpha, x, incx, tau);
}

FBR_EXPORT void cblas_zlarft(int layout, char direct, char storev, int n, int k, const double_complex *v, int ldv, const double_complex *tau, double_complex *t, int ldt) {
    (void)layout;
    zlarft_ref(direct, storev, n, k, v, ldv, tau, t, ldt);
}

