/**
 * @file lapack_auxiliary_cblas_wrappers.c
 * @brief cblas_* wrappers for faster-blaster-reference DLL — auxiliary operations.
 *
 * Auto-generated: each wrapper adds int layout (ignored, col-major assumed),
 * converts CBLAS int enum params to char for the _ref implementation,
 * and casts complex pointer types appropriately.
 */

#include "blas_attributes.h"
#include <fbr_export.h>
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
LAPACK_AUX FBR_EXPORT void cbcon_ref(int n, const float *scale, int m, float *cond);
LAPACK_AUX float_complex cconst_ref(char name);
float clange_ref(char norm, int m, int n, const float _Complex *A, int lda);
float clanhe_ref(const char *norm, const char *uplo, int n, const float _Complex *a, int lda);
FBR_EXPORT void clarf_ref(char side, char trans, int m, int n, const float _Complex *v, int incv, float _Complex tau, float _Complex *c, int ldc);
FBR_EXPORT void clarfg_ref(int n, float _Complex *alpha, float _Complex *x, int incx, float _Complex *tau);
FBR_EXPORT void clarft_ref(char direct, char storev, int n, int k, const float _Complex *v, int ldv, const float _Complex *tau, float _Complex *t, int ldt);
double dlange_ref(char norm, int m, int n, const double *A, int lda);
double dlansy_ref(const char *norm, const char *uplo, int n, const double *a, int lda);
FBR_EXPORT void dlarf_ref(char side, char trans, int m, int n, const double *v, int incv, double tau, double *c, int ldc);
FBR_EXPORT void dlarfg_ref(int n, double *alpha, double *x, int incx, double *tau);
FBR_EXPORT void dlarft_ref(char direct, char storev, int n, int k, const double *v, int ldv, const double *tau, double *t, int ldt);
float slange_ref(char norm, int m, int n, const float *A, int lda);
float slansy_ref(const char *norm, const char *uplo, int n, const float *a, int lda);
FBR_EXPORT void slarf_ref(char side, char trans, int m, int n, const float *v, int incv, float tau, float *c, int ldc);
FBR_EXPORT void slarfg_ref(int n, float *alpha, float *x, int incx, float *tau);
FBR_EXPORT void slarft_ref(char direct, char storev, int n, int k, const float *v, int ldv, const float *tau, float *t, int ldt);
double zlange_ref(char norm, int m, int n, const double _Complex *A, int lda);
double zlanhe_ref(const char *norm, const char *uplo, int n, const double _Complex *a, int lda);
FBR_EXPORT void zlarf_ref(char side, char trans, int m, int n, const double _Complex *v, int incv, double _Complex tau, double _Complex *c, int ldc);
FBR_EXPORT void zlarfg_ref(int n, double _Complex *alpha, double _Complex *x, int incx, double _Complex *tau);
FBR_EXPORT void zlarft_ref(char direct, char storev, int n, int k, const double _Complex *v, int ldv, const double _Complex *tau, double _Complex *t, int ldt);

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


/* ── Auto-generated wrappers (Cat3/Cat4 gap fill) ── */

/* cgbmvx */
/* Forward declaration */
extern void cgbmvx(void);
FBR_EXPORT void cblas_cgbmvx(void) {
    cgbmvx();
}

/* cgelsy */
/* Forward declaration */
extern void cgelsy(int *m, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, int *jpvt, float _Complex *rcond, int *rank, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void cblas_cgelsy(int m, int n, int nrhs, float _Complex *a, int lda, float _Complex *b, int ldb, int *jpvt, float _Complex *rcond, int *rank, float _Complex *work, int lwork, int *info) {
    int _m = m;
    int _n = n;
    int _nrhs = nrhs;
    int _lda = lda;
    int _ldb = ldb;
    int _lwork = lwork;
    cgelsy(&_m, &_n, &_nrhs, a, &_lda, b, &_ldb, jpvt, rcond, rank, work, &_lwork, info);
}

/* cla_gbamv */
/* Forward declaration */
extern void cla_gbamv(int *trans, int *m, int *n, int *kl, int *ku, float *alpha, float _Complex *ab, int *ldab, float _Complex *x, int *incx, float *beta, float *y, int *incy);
FBR_EXPORT void cblas_cla_gbamv(int *trans, int m, int n, int kl, int ku, float alpha, float _Complex *ab, int ldab, float _Complex *x, int incx, float beta, float *y, int incy) {
    int _m = m;
    int _n = n;
    int _kl = kl;
    int _ku = ku;
    float _alpha = alpha;
    int _ldab = ldab;
    int _incx = incx;
    float _beta = beta;
    int _incy = incy;
    cla_gbamv(trans, &_m, &_n, &_kl, &_ku, &_alpha, ab, &_ldab, x, &_incx, &_beta, y, &_incy);
}

/* clacon */
/* Forward declaration */
extern void clacon(int *n, float_complex *v, float_complex *x, float *est, int *kase);
FBR_EXPORT void cblas_clacon(int n, float_complex *v, float_complex *x, float *est, int *kase) {
    int _n = n;
    clacon(&_n, v, x, est, kase);
}

/* clacrm */
/* Forward declaration */
extern void clacrm(int *m, int *n, float _Complex *a, int *lda, float *b, int *ldb, float _Complex *c, int *ldc);
FBR_EXPORT void cblas_clacrm(int m, int n, float _Complex *a, int lda, float *b, int ldb, float _Complex *c, int ldc) {
    int _m = m;
    int _n = n;
    int _lda = lda;
    int _ldb = ldb;
    int _ldc = ldc;
    clacrm(&_m, &_n, a, &_lda, b, &_ldb, c, &_ldc);
}

/* clacrt */
/* Forward declaration */
extern void clacrt(int *n, float _Complex *cx, int *incx, float _Complex *cy, int *incy, float _Complex *c, float _Complex *s);
FBR_EXPORT void cblas_clacrt(int n, float _Complex *cx, int incx, float _Complex *cy, int incy, float _Complex *c, float _Complex *s) {
    int _n = n;
    int _incx = incx;
    int _incy = incy;
    clacrt(&_n, cx, &_incx, cy, &_incy, c, s);
}

/* claein */
/* Forward declaration */
extern void claein(int *n, float _Complex *x, float _Complex *y, float _Complex *z, int *info);
FBR_EXPORT void cblas_claein(int n, float _Complex *x, float _Complex *y, float _Complex *z, int *info) {
    int _n = n;
    claein(&_n, x, y, z, info);
}

/* claesy */
/* Forward declaration */
extern void claesy(int *n, float _Complex *x, float _Complex *y, float _Complex *z, int *info);
FBR_EXPORT void cblas_claesy(int n, float _Complex *x, float _Complex *y, float _Complex *z, int *info) {
    int _n = n;
    claesy(&_n, x, y, z, info);
}

/* claexc */
/* Forward declaration */
extern void claexc(int *n, float _Complex *x, float _Complex *y, float _Complex *z, int *info);
FBR_EXPORT void cblas_claexc(int n, float _Complex *x, float _Complex *y, float _Complex *z, int *info) {
    int _n = n;
    claexc(&_n, x, y, z, info);
}

/* clags2 */
/* Forward declaration */
extern void clags2(int *n, float _Complex *x, float _Complex *y, float _Complex *z, int *info);
FBR_EXPORT void cblas_clags2(int n, float _Complex *x, float _Complex *y, float _Complex *z, int *info) {
    int _n = n;
    clags2(&_n, x, y, z, info);
}

/* clagtf */
/* Forward declaration */
extern void clagtf(int *n, float _Complex *a, float _Complex *lambda, float _Complex *b, float _Complex *c, float _Complex *tol, float _Complex *d, int *in, int *info);
FBR_EXPORT void cblas_clagtf(int n, float _Complex *a, float _Complex *lambda, float _Complex *b, float _Complex *c, float _Complex *tol, float _Complex *d, int *in, int *info) {
    int _n = n;
    clagtf(&_n, a, lambda, b, c, tol, d, in, info);
}

/* clagtm */
/* Forward declaration */
extern void clagtm(char *trans, int *n, int *nrhs, float _Complex *alpha, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *x, int *ldx, float _Complex *beta, float _Complex *b, int *ldb);
FBR_EXPORT void cblas_clagtm(char trans, int n, int nrhs, float _Complex *alpha, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *x, int *ldx, float _Complex *beta, float _Complex *b, int ldb) {
    char _trans = trans;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    clagtm(&_trans, &_n, &_nrhs, alpha, dl, d, du, x, ldx, beta, b, &_ldb);
}

/* clagts */
/* Forward declaration */
extern void clagts(int *job, int *n, float _Complex *a, float _Complex *b, float _Complex *c, float _Complex *d, int *in, float _Complex *y, float _Complex *tol, int *info);
FBR_EXPORT void cblas_clagts(int *job, int n, float _Complex *a, float _Complex *b, float _Complex *c, float _Complex *d, int *in, float _Complex *y, float _Complex *tol, int *info) {
    int _n = n;
    clagts(job, &_n, a, b, c, d, in, y, tol, info);
}

/* clagv2 */
/* Forward declaration */
extern void clagv2(int *n, float _Complex *x, float _Complex *y, float _Complex *z, int *info);
FBR_EXPORT void cblas_clagv2(int n, float _Complex *x, float _Complex *y, float _Complex *z, int *info) {
    int _n = n;
    clagv2(&_n, x, y, z, info);
}

/* clahrd */
/* Forward declaration */
extern void clahrd(int *n, int *k, int *nb, float _Complex *a, int *lda, float _Complex *tau, float _Complex *t, int *ldt, float _Complex *y, int *ldy);
FBR_EXPORT void cblas_clahrd(int n, int k, int nb, float _Complex *a, int lda, float _Complex *tau, float _Complex *t, int ldt, float _Complex *y, int *ldy) {
    int _n = n;
    int _k = k;
    int _nb = nb;
    int _lda = lda;
    int _ldt = ldt;
    clahrd(&_n, &_k, &_nb, a, &_lda, tau, t, &_ldt, y, ldy);
}

/* claic1 */
/* Forward declaration */
extern void claic1(int *n, float _Complex *x, float _Complex *y, float _Complex *z, int *info);
FBR_EXPORT void cblas_claic1(int n, float _Complex *x, float _Complex *y, float _Complex *z, int *info) {
    int _n = n;
    claic1(&_n, x, y, z, info);
}

/* clangb */
/* Forward declaration */
extern double clangb(char *norm, char *uplo, int *n, float _Complex *a, int *lda);
FBR_EXPORT double cblas_clangb(char norm, char uplo, int n, float _Complex *a, int lda) {
    char _norm = norm;
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    return clangb(&_norm, &_uplo, &_n, a, &_lda);
}

/* clansy */
/* Forward declaration */
extern float clansy(char *norm, char *uplo, int *n, float_complex *a, int *lda, float *work);
FBR_EXPORT float cblas_clansy(char norm, char uplo, int n, float_complex *a, int lda, float *work) {
    char _norm = norm;
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    return clansy(&_norm, &_uplo, &_n, a, &_lda, work);
}

/* clantb */
/* Forward declaration */
extern double clantb(char *norm, char *uplo, int *n, float _Complex *a, int *lda);
FBR_EXPORT double cblas_clantb(char norm, char uplo, int n, float _Complex *a, int lda) {
    char _norm = norm;
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    return clantb(&_norm, &_uplo, &_n, a, &_lda);
}

/* clantp */
/* Forward declaration */
extern double clantp(char *norm, char *uplo, int *n, float _Complex *a, int *lda);
FBR_EXPORT double cblas_clantp(char norm, char uplo, int n, float _Complex *a, int lda) {
    char _norm = norm;
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    return clantp(&_norm, &_uplo, &_n, a, &_lda);
}

/* clapmt */
/* Forward declaration */
extern void clapmt(int *forwrd, int *m, int *n, float _Complex *x, int *ldx, int *k);
FBR_EXPORT void cblas_clapmt(int *forwrd, int m, int n, float _Complex *x, int *ldx, int k) {
    int _m = m;
    int _n = n;
    int _k = k;
    clapmt(forwrd, &_m, &_n, x, ldx, &_k);
}

/* claqgb */
/* Forward declaration */
extern void claqgb(int *m, int *n, int *kl, int *ku, float _Complex *ab, int *ldab, float *r, float *c, float *rowcnd, float *colcnd, float *amax, char *equed);
FBR_EXPORT void cblas_claqgb(int m, int n, int kl, int ku, float _Complex *ab, int ldab, float *r, float *c, float *rowcnd, float *colcnd, float *amax, char equed) {
    int _m = m;
    int _n = n;
    int _kl = kl;
    int _ku = ku;
    int _ldab = ldab;
    char _equed = equed;
    claqgb(&_m, &_n, &_kl, &_ku, ab, &_ldab, r, c, rowcnd, colcnd, amax, &_equed);
}

/* claqhp */
/* Forward declaration */
extern void claqhp(char *uplo, int *n, float _Complex *a, int *lda, float _Complex *s, float _Complex *scond, float _Complex *amax, char *equed);
FBR_EXPORT void cblas_claqhp(char uplo, int n, float _Complex *a, int lda, float _Complex *s, float _Complex *scond, float _Complex *amax, char equed) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    char _equed = equed;
    claqhp(&_uplo, &_n, a, &_lda, s, scond, amax, &_equed);
}

/* claqp2 */
/* Forward declaration */
extern void claqp2(char *uplo, int *n, float _Complex *a, int *lda, float _Complex *s, float _Complex *scond, float _Complex *amax, char *equed);
FBR_EXPORT void cblas_claqp2(char uplo, int n, float _Complex *a, int lda, float _Complex *s, float _Complex *scond, float _Complex *amax, char equed) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    char _equed = equed;
    claqp2(&_uplo, &_n, a, &_lda, s, scond, amax, &_equed);
}

/* claqps */
/* Forward declaration */
extern void claqps(char *uplo, int *n, float _Complex *a, int *lda, float _Complex *s, float _Complex *scond, float _Complex *amax, char *equed);
FBR_EXPORT void cblas_claqps(char uplo, int n, float _Complex *a, int lda, float _Complex *s, float _Complex *scond, float _Complex *amax, char equed) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    char _equed = equed;
    claqps(&_uplo, &_n, a, &_lda, s, scond, amax, &_equed);
}

/* claqsb */
/* Forward declaration */
extern void claqsb(char *uplo, int *n, float _Complex *a, int *lda, float _Complex *s, float _Complex *scond, float _Complex *amax, char *equed);
FBR_EXPORT void cblas_claqsb(char uplo, int n, float _Complex *a, int lda, float _Complex *s, float _Complex *scond, float _Complex *amax, char equed) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    char _equed = equed;
    claqsb(&_uplo, &_n, a, &_lda, s, scond, amax, &_equed);
}

/* claqsp */
/* Forward declaration */
extern void claqsp(char *uplo, int *n, float _Complex *a, int *lda, float _Complex *s, float _Complex *scond, float _Complex *amax, char *equed);
FBR_EXPORT void cblas_claqsp(char uplo, int n, float _Complex *a, int lda, float _Complex *s, float _Complex *scond, float _Complex *amax, char equed) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    char _equed = equed;
    claqsp(&_uplo, &_n, a, &_lda, s, scond, amax, &_equed);
}

/* claqsy */
/* Forward declaration */
extern void claqsy(char *uplo, int *n, float _Complex *a, int *lda, float _Complex *s, float _Complex *scond, float _Complex *amax, char *equed);
FBR_EXPORT void cblas_claqsy(char uplo, int n, float _Complex *a, int lda, float _Complex *s, float _Complex *scond, float _Complex *amax, char equed) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    char _equed = equed;
    claqsy(&_uplo, &_n, a, &_lda, s, scond, amax, &_equed);
}

/* clarfb */
/* Forward declaration */
extern void clarfb(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, float _Complex *v, int *ldv, float _Complex *t, int *ldt, float _Complex *c, int *ldc, float _Complex *work, int *ldwork);
FBR_EXPORT void cblas_clarfb(char side, char trans, char direct, char storev, int m, int n, int k, float _Complex *v, int *ldv, float _Complex *t, int ldt, float _Complex *c, int ldc, float _Complex *work, int ldwork) {
    char _side = side;
    char _trans = trans;
    char _direct = direct;
    char _storev = storev;
    int _m = m;
    int _n = n;
    int _k = k;
    int _ldt = ldt;
    int _ldc = ldc;
    int _ldwork = ldwork;
    clarfb(&_side, &_trans, &_direct, &_storev, &_m, &_n, &_k, v, ldv, t, &_ldt, c, &_ldc, work, &_ldwork);
}

/* clarfx */
/* Forward declaration */
extern void clarfx(char *side, char *trans, int *m, int *n, int *k, float _Complex *v, int *incv, float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work);
FBR_EXPORT void cblas_clarfx(char side, char trans, int m, int n, int k, float _Complex *v, int *incv, float _Complex *tau, float _Complex *c, int ldc, float _Complex *work) {
    char _side = side;
    char _trans = trans;
    int _m = m;
    int _n = n;
    int _k = k;
    int _ldc = ldc;
    clarfx(&_side, &_trans, &_m, &_n, &_k, v, incv, tau, c, &_ldc, work);
}

/* clargv */
/* Forward declaration */
extern void clargv(int *n, float _Complex *x, int *incx, float _Complex *y, int *incy, float *c, float _Complex *s, int *incc);
FBR_EXPORT void cblas_clargv(int n, float _Complex *x, int incx, float _Complex *y, int incy, float *c, float _Complex *s, int *incc) {
    int _n = n;
    int _incx = incx;
    int _incy = incy;
    clargv(&_n, x, &_incx, y, &_incy, c, s, incc);
}

/* clarnv */
/* Forward declaration */
extern void clarnv(int *idist, unsigned int *iseed, int *n, float_complex *x);
FBR_EXPORT void cblas_clarnv(int *idist, unsigned int *iseed, int n, float_complex *x) {
    int _n = n;
    clarnv(idist, iseed, &_n, x);
}

/* clartv */
/* Forward declaration */
extern void clartv(int *n, float _Complex *x, int *incx, float _Complex *y, int *incy, float *c, float _Complex *s, int *incc);
FBR_EXPORT void cblas_clartv(int n, float _Complex *x, int incx, float _Complex *y, int incy, float *c, float _Complex *s, int *incc) {
    int _n = n;
    int _incx = incx;
    int _incy = incy;
    clartv(&_n, x, &_incx, y, &_incy, c, s, incc);
}

/* clarz */
/* Forward declaration */
extern void clarz(char *side, char *trans, int *m, int *n, int *l, float _Complex *a, int *lda, float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork);
FBR_EXPORT void cblas_clarz(char side, char trans, int m, int n, int l, float _Complex *a, int lda, float _Complex *tau, float _Complex *c, int ldc, float _Complex *work, int lwork) {
    char _side = side;
    char _trans = trans;
    int _m = m;
    int _n = n;
    int _l = l;
    int _lda = lda;
    int _ldc = ldc;
    int _lwork = lwork;
    clarz(&_side, &_trans, &_m, &_n, &_l, a, &_lda, tau, c, &_ldc, work, &_lwork);
}

/* clarzb */
/* Forward declaration */
extern void clarzb(char *side, char *trans, int *m, int *n, int *l, float _Complex *a, int *lda, float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork);
FBR_EXPORT void cblas_clarzb(char side, char trans, int m, int n, int l, float _Complex *a, int lda, float _Complex *tau, float _Complex *c, int ldc, float _Complex *work, int lwork) {
    char _side = side;
    char _trans = trans;
    int _m = m;
    int _n = n;
    int _l = l;
    int _lda = lda;
    int _ldc = ldc;
    int _lwork = lwork;
    clarzb(&_side, &_trans, &_m, &_n, &_l, a, &_lda, tau, c, &_ldc, work, &_lwork);
}

/* clarzt */
/* Forward declaration */
extern void clarzt(char *side, char *trans, int *m, int *n, int *l, float _Complex *a, int *lda, float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork);
FBR_EXPORT void cblas_clarzt(char side, char trans, int m, int n, int l, float _Complex *a, int lda, float _Complex *tau, float _Complex *c, int ldc, float _Complex *work, int lwork) {
    char _side = side;
    char _trans = trans;
    int _m = m;
    int _n = n;
    int _l = l;
    int _lda = lda;
    int _ldc = ldc;
    int _lwork = lwork;
    clarzt(&_side, &_trans, &_m, &_n, &_l, a, &_lda, tau, c, &_ldc, work, &_lwork);
}

/* clatbs */
/* Forward declaration */
extern void clatbs(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, float _Complex *ab, int *ldab, float _Complex *x, float _Complex *scale, float _Complex *cnorm, int *info);
FBR_EXPORT void cblas_clatbs(char uplo, char trans, char diag, char *normin, int n, int kd, float _Complex *ab, int ldab, float _Complex *x, float _Complex *scale, float _Complex *cnorm, int *info) {
    char _uplo = uplo;
    char _trans = trans;
    char _diag = diag;
    int _n = n;
    int _kd = kd;
    int _ldab = ldab;
    clatbs(&_uplo, &_trans, &_diag, normin, &_n, &_kd, ab, &_ldab, x, scale, cnorm, info);
}

/* clatdf */
/* Forward declaration */
extern void clatdf(int *ijob, int *n, float _Complex *z, int *ldz, float _Complex *rhs, float _Complex *rdsum, float _Complex *rdscal, int *ipiv, int *jpiv);
FBR_EXPORT void cblas_clatdf(int *ijob, int n, float _Complex *z, int ldz, float _Complex *rhs, float _Complex *rdsum, float _Complex *rdscal, int *ipiv, int *jpiv) {
    int _n = n;
    int _ldz = ldz;
    clatdf(ijob, &_n, z, &_ldz, rhs, rdsum, rdscal, ipiv, jpiv);
}

/* clatps */
/* Forward declaration */
extern void clatps(char *uplo, char *trans, char *diag, char *normin, int *n, float _Complex *ap, float _Complex *x, float _Complex *scale, float _Complex *cnorm, int *info);
FBR_EXPORT void cblas_clatps(char uplo, char trans, char diag, char *normin, int n, float _Complex *ap, float _Complex *x, float _Complex *scale, float _Complex *cnorm, int *info) {
    char _uplo = uplo;
    char _trans = trans;
    char _diag = diag;
    int _n = n;
    clatps(&_uplo, &_trans, &_diag, normin, &_n, ap, x, scale, cnorm, info);
}

/* clatrd */
/* Forward declaration */
extern void clatrd(char *uplo, int *n, int *nb, float _Complex *a, int *lda, float _Complex *e, float _Complex *tau, float _Complex *w, int *ldw);
FBR_EXPORT void cblas_clatrd(char uplo, int n, int nb, float _Complex *a, int lda, float _Complex *e, float _Complex *tau, float _Complex *w, int *ldw) {
    char _uplo = uplo;
    int _n = n;
    int _nb = nb;
    int _lda = lda;
    clatrd(&_uplo, &_n, &_nb, a, &_lda, e, tau, w, ldw);
}

/* clatrs */
/* Forward declaration */
extern void clatrs(char *uplo, char *trans, char *diag, char *normin, int *n, float _Complex *a, int *lda, float _Complex *x, float _Complex *scale, float _Complex *cnorm, int *info);
FBR_EXPORT void cblas_clatrs(char uplo, char trans, char diag, char *normin, int n, float _Complex *a, int lda, float _Complex *x, float _Complex *scale, float _Complex *cnorm, int *info) {
    char _uplo = uplo;
    char _trans = trans;
    char _diag = diag;
    int _n = n;
    int _lda = lda;
    clatrs(&_uplo, &_trans, &_diag, normin, &_n, a, &_lda, x, scale, cnorm, info);
}

/* clatrz */
/* Forward declaration */
extern void clatrz(int *m, int *n, int *l, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work);
FBR_EXPORT void cblas_clatrz(int m, int n, int l, float _Complex *a, int lda, float _Complex *tau, float _Complex *work) {
    int _m = m;
    int _n = n;
    int _l = l;
    int _lda = lda;
    clatrz(&_m, &_n, &_l, a, &_lda, tau, work);
}

/* clauu2 */
/* Forward declaration */
extern void clauu2(char *uplo, int *n, float _Complex *a, int *lda, int *info);
FBR_EXPORT void cblas_clauu2(char uplo, int n, float _Complex *a, int lda, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    clauu2(&_uplo, &_n, a, &_lda, info);
}

/* clauum */
/* Forward declaration */
extern void clauum(char *uplo, int *n, float _Complex *a, int *lda, int *info);
FBR_EXPORT void cblas_clauum(char uplo, int n, float _Complex *a, int lda, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    clauum(&_uplo, &_n, a, &_lda, info);
}

/* csrscl */
/* Forward declaration */
extern void csrscl(int *n, float *x, int *incx, float *y, int *incy, float *c, float *s, int *incc);
FBR_EXPORT void cblas_csrscl(int n, float *x, int incx, float *y, int incy, float *c, float *s, int *incc) {
    int _n = n;
    int _incx = incx;
    int _incy = incy;
    csrscl(&_n, x, &_incx, y, &_incy, c, s, incc);
}

/* ctgex2 */
/* Forward declaration */
extern void ctgex2(int *wantq, int *wantz, int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb, float _Complex *q, int *ldq, float _Complex *z, int *ldz, int *j1, int *info);
FBR_EXPORT void cblas_ctgex2(int wantq, int wantz, int n, float _Complex *a, int lda, float _Complex *b, int ldb, float _Complex *q, int ldq, float _Complex *z, int ldz, int j1, int *info) {
    int _wantq = wantq;
    int _wantz = wantz;
    int _n = n;
    int _lda = lda;
    int _ldb = ldb;
    int _ldq = ldq;
    int _ldz = ldz;
    int _j1 = j1;
    ctgex2(&_wantq, &_wantz, &_n, a, &_lda, b, &_ldb, q, &_ldq, z, &_ldz, &_j1, info);
}

/* dgbmvx */
/* Forward declaration */
extern void dgbmvx(int *n, int *info);
FBR_EXPORT void cblas_dgbmvx(int n, int *info) {
    int _n = n;
    dgbmvx(&_n, info);
}

/* dgels */
/* Forward declaration */
extern void dgels(char *trans, int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, double *work, int *lwork, int *info);
FBR_EXPORT void cblas_dgels(char trans, int m, int n, int nrhs, double *a, int lda, double *b, int ldb, double *work, int lwork, int *info) {
    char _trans = trans;
    int _m = m;
    int _n = n;
    int _nrhs = nrhs;
    int _lda = lda;
    int _ldb = ldb;
    int _lwork = lwork;
    dgels(&_trans, &_m, &_n, &_nrhs, a, &_lda, b, &_ldb, work, &_lwork, info);
}

/* dgelsy */
/* Forward declaration */
extern void dgelsy(int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, int *jpvt, double *rcond, int *rank, double *work, int *lwork, int *info);
FBR_EXPORT void cblas_dgelsy(int m, int n, int nrhs, double *a, int lda, double *b, int ldb, int *jpvt, double rcond, int *rank, double *work, int lwork, int *info) {
    int _m = m;
    int _n = n;
    int _nrhs = nrhs;
    int _lda = lda;
    int _ldb = ldb;
    double _rcond = rcond;
    int _lwork = lwork;
    dgelsy(&_m, &_n, &_nrhs, a, &_lda, b, &_ldb, jpvt, &_rcond, rank, work, &_lwork, info);
}

/* dla_gbamv */
/* Forward declaration */
extern void dla_gbamv(int *trans, int *m, int *n, int *kl, int *ku, double *alpha, double *ab, int *ldab, double *x, int *incx, double *beta, double *y, int *incy);
FBR_EXPORT void cblas_dla_gbamv(int *trans, int m, int n, int kl, int ku, double alpha, double *ab, int ldab, double *x, int incx, double beta, double *y, int incy) {
    int _m = m;
    int _n = n;
    int _kl = kl;
    int _ku = ku;
    double _alpha = alpha;
    int _ldab = ldab;
    int _incx = incx;
    double _beta = beta;
    int _incy = incy;
    dla_gbamv(trans, &_m, &_n, &_kl, &_ku, &_alpha, ab, &_ldab, x, &_incx, &_beta, y, &_incy);
}

/* dlacon */
/* Forward declaration */
extern void dlacon(int *n, double *v, double *x, double *est, int *kase);
FBR_EXPORT void cblas_dlacon(int n, double *v, double *x, double *est, int *kase) {
    int _n = n;
    dlacon(&_n, v, x, est, kase);
}

/* dlaeda */
/* Forward declaration */
extern void dlaeda(int *n, int *tlvls, int *curlvl, int *curpbm, int *prmptr, int *perm, int *givptr, int *givcol, double *givnum, double *q, int *qptr, double *z, int *zptr, double *work, int *info);
FBR_EXPORT void cblas_dlaeda(int n, int *tlvls, int *curlvl, int *curpbm, int *prmptr, int *perm, int *givptr, int *givcol, double *givnum, double *q, int *qptr, double *z, int *zptr, double *work, int *info) {
    int _n = n;
    dlaeda(&_n, tlvls, curlvl, curpbm, prmptr, perm, givptr, givcol, givnum, q, qptr, z, zptr, work, info);
}

/* dlaein */
/* Forward declaration */
extern void dlaein(int *rightv, int *noinit, int *n, double *d, double *e, double *e2, int *m, double *w, double *z, int *ldz, double *b, double *bwk, int *info);
FBR_EXPORT void cblas_dlaein(int *rightv, int *noinit, int n, double *d, double *e, double *e2, int m, double *w, double *z, int ldz, double *b, double *bwk, int *info) {
    int _n = n;
    int _m = m;
    int _ldz = ldz;
    dlaein(rightv, noinit, &_n, d, e, e2, &_m, w, z, &_ldz, b, bwk, info);
}

/* dlaev2 */
/* Forward declaration */
extern void dlaev2(double *a, double *b, double *c, double *rt1, double *rt2, double *cs1, double *sn1);
FBR_EXPORT void cblas_dlaev2(double *a, double *b, double *c, double *rt1, double *rt2, double *cs1, double *sn1) {
    dlaev2(a, b, c, rt1, rt2, cs1, sn1);
}

/* dlaexc */
/* Forward declaration */
extern void dlaexc(int *wantq, int *n, double *t, int *ldt, double *q, int *ldq, int *j1, int *n1, int *n2, double *work, int *info);
FBR_EXPORT void cblas_dlaexc(int wantq, int n, double *t, int ldt, double *q, int ldq, int j1, int n1, int n2, double *work, int *info) {
    int _wantq = wantq;
    int _n = n;
    int _ldt = ldt;
    int _ldq = ldq;
    int _j1 = j1;
    int _n1 = n1;
    int _n2 = n2;
    dlaexc(&_wantq, &_n, t, &_ldt, q, &_ldq, &_j1, &_n1, &_n2, work, info);
}

/* dlags2 */
/* Forward declaration */
extern void dlags2(int *n, double *x, double *y, double *z, int *info);
FBR_EXPORT void cblas_dlags2(int n, double *x, double *y, double *z, int *info) {
    int _n = n;
    dlags2(&_n, x, y, z, info);
}

/* dlagtf */
/* Forward declaration */
extern void dlagtf(int *n, double *a, double *lambda, double *b, double *c, double *tol, double *d, int *in, int *info);
FBR_EXPORT void cblas_dlagtf(int n, double *a, double *lambda, double *b, double *c, double tol, double *d, int *in, int *info) {
    int _n = n;
    double _tol = tol;
    dlagtf(&_n, a, lambda, b, c, &_tol, d, in, info);
}

/* dlagtm */
/* Forward declaration */
extern void dlagtm(char *trans, int *n, int *nrhs, double *alpha, double *dl, double *d, double *du, double *x, int *ldx, double *beta, double *b, int *ldb);
FBR_EXPORT void cblas_dlagtm(char trans, int n, int nrhs, double alpha, double *dl, double *d, double *du, double *x, int *ldx, double beta, double *b, int ldb) {
    char _trans = trans;
    int _n = n;
    int _nrhs = nrhs;
    double _alpha = alpha;
    double _beta = beta;
    int _ldb = ldb;
    dlagtm(&_trans, &_n, &_nrhs, &_alpha, dl, d, du, x, ldx, &_beta, b, &_ldb);
}

/* dlagts */
/* Forward declaration */
extern void dlagts(int *job, int *n, double *a, double *b, double *c, double *d, int *in, double *y, double *tol, int *info);
FBR_EXPORT void cblas_dlagts(int *job, int n, double *a, double *b, double *c, double *d, int *in, double *y, double tol, int *info) {
    int _n = n;
    double _tol = tol;
    dlagts(job, &_n, a, b, c, d, in, y, &_tol, info);
}

/* dlagv2 */
/* Forward declaration */
extern void dlagv2(int *n, double *x, double *y, double *z, int *info);
FBR_EXPORT void cblas_dlagv2(int n, double *x, double *y, double *z, int *info) {
    int _n = n;
    dlagv2(&_n, x, y, z, info);
}

/* dlaic1 */
/* Forward declaration */
extern void dlaic1(int *n, double *x, double *y, double *z, int *info);
FBR_EXPORT void cblas_dlaic1(int n, double *x, double *y, double *z, int *info) {
    int _n = n;
    dlaic1(&_n, x, y, z, info);
}

/* dlangb */
/* Forward declaration */
extern double dlangb(char *norm, char *uplo, int *n, double *a, int *lda);
FBR_EXPORT double cblas_dlangb(char norm, char uplo, int n, double *a, int lda) {
    char _norm = norm;
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    return dlangb(&_norm, &_uplo, &_n, a, &_lda);
}

/* dlangt */
/* Forward declaration */
extern double dlangt_(char *norm, int *n, double *dl, double *d, double *du);
FBR_EXPORT double cblas_dlangt(char norm, int n, double *dl, double *d, double *du) {
    char _norm = norm;
    int _n = n;
    return dlangt_(&_norm, &_n, dl, d, du);
}

/* dlansb */
/* Forward declaration */
extern double dlansb(char *norm, char *uplo, int *n, int *k, double *ab, int *ldab, double *work);
FBR_EXPORT double cblas_dlansb(char norm, char uplo, int n, int k, double *ab, int ldab, double *work) {
    char _norm = norm;
    char _uplo = uplo;
    int _n = n;
    int _k = k;
    int _ldab = ldab;
    return dlansb(&_norm, &_uplo, &_n, &_k, ab, &_ldab, work);
}

/* dlansp */
/* Forward declaration */
extern double dlansp(char *norm, char *uplo, int *n, double *ap, double *work);
FBR_EXPORT double cblas_dlansp(char norm, char uplo, int n, double *ap, double *work) {
    char _norm = norm;
    char _uplo = uplo;
    int _n = n;
    return dlansp(&_norm, &_uplo, &_n, ap, work);
}

/* dlanst */
/* Forward declaration */
extern double dlanst_(char *norm, int *n, double *d, double *e);
FBR_EXPORT double cblas_dlanst(char norm, int n, double *d, double *e) {
    char _norm = norm;
    int _n = n;
    return dlanst_(&_norm, &_n, d, e);
}

/* dlantb */
/* Forward declaration */
extern double dlantb(char *norm, char *uplo, int *n, double *a, int *lda);
FBR_EXPORT double cblas_dlantb(char norm, char uplo, int n, double *a, int lda) {
    char _norm = norm;
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    return dlantb(&_norm, &_uplo, &_n, a, &_lda);
}

/* dlantp */
/* Forward declaration */
extern double dlantp(char *norm, char *uplo, int *n, double *a, int *lda);
FBR_EXPORT double cblas_dlantp(char norm, char uplo, int n, double *a, int lda) {
    char _norm = norm;
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    return dlantp(&_norm, &_uplo, &_n, a, &_lda);
}

/* dlapmt */
/* Forward declaration */
extern void dlapmt(int *forwrd, int *m, int *n, double *x, int *ldx, int *k);
FBR_EXPORT void cblas_dlapmt(int *forwrd, int m, int n, double *x, int *ldx, int k) {
    int _m = m;
    int _n = n;
    int _k = k;
    dlapmt(forwrd, &_m, &_n, x, ldx, &_k);
}

/* dlapy2 */
/* Forward declaration */
extern double dlapy2(double *x, double *y);
FBR_EXPORT double cblas_dlapy2(double *x, double *y) {
    return dlapy2(x, y);
}

/* dlapy3 */
/* Forward declaration */
extern double dlapy3(double *x, double *y, double *z);
FBR_EXPORT double cblas_dlapy3(double *x, double *y, double *z) {
    return dlapy3(x, y, z);
}

/* dlaqgb */
/* Forward declaration */
extern void dlaqgb(int *m, int *n, int *kl, int *ku, double *ab, int *ldab, double *r, double *c, double *rowcnd, double *colcnd, double *amax, char *equed);
FBR_EXPORT void cblas_dlaqgb(int m, int n, int kl, int ku, double *ab, int ldab, double *r, double *c, double *rowcnd, double *colcnd, double *amax, char equed) {
    int _m = m;
    int _n = n;
    int _kl = kl;
    int _ku = ku;
    int _ldab = ldab;
    char _equed = equed;
    dlaqgb(&_m, &_n, &_kl, &_ku, ab, &_ldab, r, c, rowcnd, colcnd, amax, &_equed);
}

/* dlaqp2 */
/* Forward declaration */
extern void dlaqp2(char *uplo, int *n, double *a, int *lda, double *s, double *scond, double *amax, char *equed);
FBR_EXPORT void cblas_dlaqp2(char uplo, int n, double *a, int lda, double *s, double *scond, double *amax, char equed) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    char _equed = equed;
    dlaqp2(&_uplo, &_n, a, &_lda, s, scond, amax, &_equed);
}

/* dlaqr0 */
/* Forward declaration */
extern void dlaqr0(int *wantt, int *wantz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *wr, double *wi, int *iloz, int *ihiz, double *z, int *ldz, double *work, int *lwork, int *info);
FBR_EXPORT void cblas_dlaqr0(int *wantt, int wantz, int n, int ilo, int ihi, double *h, int ldh, double *wr, double *wi, int *iloz, int *ihiz, double *z, int ldz, double *work, int lwork, int *info) {
    int _wantz = wantz;
    int _n = n;
    int _ilo = ilo;
    int _ihi = ihi;
    int _ldh = ldh;
    int _ldz = ldz;
    int _lwork = lwork;
    dlaqr0(wantt, &_wantz, &_n, &_ilo, &_ihi, h, &_ldh, wr, wi, iloz, ihiz, z, &_ldz, work, &_lwork, info);
}

/* dlaqr1 */
/* Forward declaration */
extern void dlaqr1(int *n, double *h, int *ldh, double *sr, double *si, double *cr, double *ci);
FBR_EXPORT void cblas_dlaqr1(int n, double *h, int ldh, double *sr, double *si, double *cr, double *ci) {
    int _n = n;
    int _ldh = ldh;
    dlaqr1(&_n, h, &_ldh, sr, si, cr, ci);
}

/* dlaqr2 */
/* Forward declaration */
extern void dlaqr2(int *wantz, int *n, int *ktop, int *kbot, int *nw, double *h, int *ldh, int *iloz, int *ihiz, double *z, int *ldz, int *ns, int *nd, double *sr, double *si, double *w, int *ldw, double *a, int *lda, int *ldb, double *b, int *ldb_b, double *work, int *lwork);
FBR_EXPORT void cblas_dlaqr2(int wantz, int n, int ktop, int kbot, int *nw, double *h, int ldh, int *iloz, int *ihiz, double *z, int ldz, int *ns, int *nd, double *sr, double *si, double *w, int *ldw, double *a, int lda, int ldb, double *b, int *ldb_b, double *work, int lwork) {
    int _wantz = wantz;
    int _n = n;
    int _ktop = ktop;
    int _kbot = kbot;
    int _ldh = ldh;
    int _ldz = ldz;
    int _lda = lda;
    int _ldb = ldb;
    int _lwork = lwork;
    dlaqr2(&_wantz, &_n, &_ktop, &_kbot, nw, h, &_ldh, iloz, ihiz, z, &_ldz, ns, nd, sr, si, w, ldw, a, &_lda, &_ldb, b, ldb_b, work, &_lwork);
}

/* dlaqsb */
/* Forward declaration */
extern void dlaqsb(char *uplo, int *n, double *a, int *lda, double *s, double *scond, double *amax, char *equed);
FBR_EXPORT void cblas_dlaqsb(char uplo, int n, double *a, int lda, double *s, double *scond, double *amax, char equed) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    char _equed = equed;
    dlaqsb(&_uplo, &_n, a, &_lda, s, scond, amax, &_equed);
}

/* dlaqsp */
/* Forward declaration */
extern void dlaqsp(char *uplo, int *n, double *a, int *lda, double *s, double *scond, double *amax, char *equed);
FBR_EXPORT void cblas_dlaqsp(char uplo, int n, double *a, int lda, double *s, double *scond, double *amax, char equed) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    char _equed = equed;
    dlaqsp(&_uplo, &_n, a, &_lda, s, scond, amax, &_equed);
}

/* dlar1v */
/* Forward declaration */
extern void dlar1v(int *n, int *b1, int *bn, double *lamb, double *d, double *l, double *ld, double *lld, double *pivmin, double *gaptol, double *z, int *wantnc, int *negcnt, double *ztz, double *mingma, int *r, int *isuppz, double *work);
FBR_EXPORT void cblas_dlar1v(int n, int *b1, int *bn, double *lamb, double *d, double *l, double *ld, double *lld, double *pivmin, double *gaptol, double *z, int *wantnc, int *negcnt, double *ztz, double *mingma, int *r, int *isuppz, double *work) {
    int _n = n;
    dlar1v(&_n, b1, bn, lamb, d, l, ld, lld, pivmin, gaptol, z, wantnc, negcnt, ztz, mingma, r, isuppz, work);
}

/* dlar2v */
/* Forward declaration */
extern void dlar2v(int *n, double *x, int *incx, double *y, int *incy, double *c, double *s, int *incc);
FBR_EXPORT void cblas_dlar2v(int n, double *x, int incx, double *y, int incy, double *c, double *s, int *incc) {
    int _n = n;
    int _incx = incx;
    int _incy = incy;
    dlar2v(&_n, x, &_incx, y, &_incy, c, s, incc);
}

/* dlarge */
/* Forward declaration */
extern void dlarge(int *n, double *a, int *lda, int *iseed, double *work, int *info);
FBR_EXPORT void cblas_dlarge(int n, double *a, int lda, int *iseed, double *work, int *info) {
    int _n = n;
    int _lda = lda;
    dlarge(&_n, a, &_lda, iseed, work, info);
}

/* dlarnv */
/* Forward declaration */
extern void dlarnv(int *idist, unsigned int *iseed, int *n, double *x);
FBR_EXPORT void cblas_dlarnv(int *idist, unsigned int *iseed, int n, double *x) {
    int _n = n;
    dlarnv(idist, iseed, &_n, x);
}

/* dlarra */
/* Forward declaration */
extern void dlarra(int *n, double *d, double *e, double *e2, int *spltpnt, double *rtol1, double *rtol2);
FBR_EXPORT void cblas_dlarra(int n, double *d, double *e, double *e2, int *spltpnt, double *rtol1, double *rtol2) {
    int _n = n;
    dlarra(&_n, d, e, e2, spltpnt, rtol1, rtol2);
}

/* dlarrb */
/* Forward declaration */
extern void dlarrb(int *n, double *d, double *lld, int *ifirst, int *ilast, double *rtol1, double *rtol2, int *offset, double *w, double *wgap, double *werr, double *work, int *iwork, double *pivmin, double *spdiam, int *twist, int *info);
FBR_EXPORT void cblas_dlarrb(int n, double *d, double *lld, int *ifirst, int *ilast, double *rtol1, double *rtol2, int *offset, double *w, double *wgap, double *werr, double *work, int *iwork, double *pivmin, double *spdiam, int *twist, int *info) {
    int _n = n;
    dlarrb(&_n, d, lld, ifirst, ilast, rtol1, rtol2, offset, w, wgap, werr, work, iwork, pivmin, spdiam, twist, info);
}

/* dlarrc */
/* Forward declaration */
extern void dlarrc(char *jobt, int *n, double *vl, double *vu, double *d, double *e, double *pivmin, int *isplit, int *m, int *tlmax, double *lam, int *iwork, int *info);
FBR_EXPORT void cblas_dlarrc(char *jobt, int n, double *vl, double *vu, double *d, double *e, double *pivmin, int *isplit, int m, int *tlmax, double *lam, int *iwork, int *info) {
    int _n = n;
    int _m = m;
    dlarrc(jobt, &_n, vl, vu, d, e, pivmin, isplit, &_m, tlmax, lam, iwork, info);
}

/* dlarrd */
/* Forward declaration */
extern void dlarrd(char *range, char *order, int *n, double *vl, double *vu, int *il, int *iu, double *gers, double *reltol, double *d, double *e, double *e2, double *pivmin, int *nsplit, int *isplit, int *m, double *w, double *werr, double *wl, double *wu, int *iblock, int *indexw, double *work, int *iwork, int *info);
FBR_EXPORT void cblas_dlarrd(char range, char order, int n, double *vl, double *vu, int il, int iu, double *gers, double *reltol, double *d, double *e, double *e2, double *pivmin, int nsplit, int *isplit, int m, double *w, double *werr, double *wl, double *wu, int *iblock, int *indexw, double *work, int *iwork, int *info) {
    char _range = range;
    char _order = order;
    int _n = n;
    int _il = il;
    int _iu = iu;
    int _nsplit = nsplit;
    int _m = m;
    dlarrd(&_range, &_order, &_n, vl, vu, &_il, &_iu, gers, reltol, d, e, e2, pivmin, &_nsplit, isplit, &_m, w, werr, wl, wu, iblock, indexw, work, iwork, info);
}

/* dlarre */
/* Forward declaration */
extern void dlarre(char *range, int *n, double *vl, double *vu, int *il, int *iu, double *d, double *e, double *e2, double *rtol1, double *rtol2, double *spltol, int *nsplit, int *isplit, int *m, double *w, double *werr, double *wgap, int *iblock, int *indexw, double *gers, double *pivmin, double *work, int *iwork, int *info);
FBR_EXPORT void cblas_dlarre(char range, int n, double *vl, double *vu, int il, int iu, double *d, double *e, double *e2, double *rtol1, double *rtol2, double *spltol, int nsplit, int *isplit, int m, double *w, double *werr, double *wgap, int *iblock, int *indexw, double *gers, double *pivmin, double *work, int *iwork, int *info) {
    char _range = range;
    int _n = n;
    int _il = il;
    int _iu = iu;
    int _nsplit = nsplit;
    int _m = m;
    dlarre(&_range, &_n, vl, vu, &_il, &_iu, d, e, e2, rtol1, rtol2, spltol, &_nsplit, isplit, &_m, w, werr, wgap, iblock, indexw, gers, pivmin, work, iwork, info);
}

/* dlas2 */
/* Forward declaration */
extern void dlas2(double *a, double *b, double *c, double *rt1, double *rt2);
FBR_EXPORT void cblas_dlas2(double *a, double *b, double *c, double *rt1, double *rt2) {
    dlas2(a, b, c, rt1, rt2);
}

/* dlasd5 */
/* Forward declaration */
extern void dlasd5(int *i, double *d, double *z, double *delta, double *rho, double *dsigma, double *work);
FBR_EXPORT void cblas_dlasd5(int i, double *d, double *z, double *delta, double *rho, double *dsigma, double *work) {
    int _i = i;
    dlasd5(&_i, d, z, delta, rho, dsigma, work);
}

/* dlasd6 */
/* Forward declaration */
extern void dlasd6(int *icompq, int *nl, int *nr, int *sqre, double *d, double *vf, double *vl, double *alpha, double *beta, int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, double *givnum, int *ldgnum, double *poles, double *difl, double *difr, double *z, int *k, double *c, double *s, double *work, int *iwork, int *info);
FBR_EXPORT void cblas_dlasd6(int *icompq, int *nl, int *nr, int *sqre, double *d, double *vf, double *vl, double alpha, double beta, int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, double *givnum, int *ldgnum, double *poles, double *difl, double *difr, double *z, int k, double *c, double *s, double *work, int *iwork, int *info) {
    double _alpha = alpha;
    double _beta = beta;
    int _k = k;
    dlasd6(icompq, nl, nr, sqre, d, vf, vl, &_alpha, &_beta, idxq, perm, givptr, givcol, ldgcol, givnum, ldgnum, poles, difl, difr, z, &_k, c, s, work, iwork, info);
}

/* dlasd7 */
/* Forward declaration */
extern void dlasd7(int *icompq, int *nl, int *nr, int *sqre, int *k, double *d, double *z, double *zw, int *dsigma, double *w, double *ww, int *perm, int *givptr, int *givcol, int *ldgcol, double *givnum, int *ldgnum, int *info);
FBR_EXPORT void cblas_dlasd7(int *icompq, int *nl, int *nr, int *sqre, int k, double *d, double *z, double *zw, int *dsigma, double *w, double *ww, int *perm, int *givptr, int *givcol, int *ldgcol, double *givnum, int *ldgnum, int *info) {
    int _k = k;
    dlasd7(icompq, nl, nr, sqre, &_k, d, z, zw, dsigma, w, ww, perm, givptr, givcol, ldgcol, givnum, ldgnum, info);
}

/* dlasd8 */
/* Forward declaration */
extern void dlasd8(int *icompq, int *k, double *d, double *z, double *vf, double *vl, double *difl, double *difr, int *lddifr, double *dsigma, double *work, int *info);
FBR_EXPORT void cblas_dlasd8(int *icompq, int k, double *d, double *z, double *vf, double *vl, double *difl, double *difr, int *lddifr, double *dsigma, double *work, int *info) {
    int _k = k;
    dlasd8(icompq, &_k, d, z, vf, vl, difl, difr, lddifr, dsigma, work, info);
}

/* dlaset */
/* Forward declaration */
extern void dlaset(char *uplo, int *m, int *n, double *alpha, double *beta, double *a, int *lda);
FBR_EXPORT void cblas_dlaset(char uplo, int m, int n, double alpha, double beta, double *a, int lda) {
    char _uplo = uplo;
    int _m = m;
    int _n = n;
    double _alpha = alpha;
    double _beta = beta;
    int _lda = lda;
    dlaset(&_uplo, &_m, &_n, &_alpha, &_beta, a, &_lda);
}

/* dlasq4 */
/* Forward declaration */
extern void dlasq4(int *i0, int *n0, double *z, int *pp, int *n0in, double *dmin, double *dmin1, double *dmin2, double *dn, double *dn1, double *dn2, double *tau, int *ttype, double *g);
FBR_EXPORT void cblas_dlasq4(int i0, int n0, double *z, int *pp, int *n0in, double *dmin, double *dmin1, double *dmin2, double *dn, double *dn1, double *dn2, double *tau, int *ttype, double *g) {
    int _i0 = i0;
    int _n0 = n0;
    dlasq4(&_i0, &_n0, z, pp, n0in, dmin, dmin1, dmin2, dn, dn1, dn2, tau, ttype, g);
}

/* dlasq5 */
/* Forward declaration */
extern void dlasq5(int *i0, int *n0, double *z, int *pp, double *tau, double *sigma, double *dmin, double *dmin1, double *dmin2, double *dn, double *dnm1, double *dnm2, int *ieee);
FBR_EXPORT void cblas_dlasq5(int i0, int n0, double *z, int *pp, double *tau, double sigma, double *dmin, double *dmin1, double *dmin2, double *dn, double *dnm1, double *dnm2, int *ieee) {
    int _i0 = i0;
    int _n0 = n0;
    double _sigma = sigma;
    dlasq5(&_i0, &_n0, z, pp, tau, &_sigma, dmin, dmin1, dmin2, dn, dnm1, dnm2, ieee);
}

/* dlasq6 */
/* Forward declaration */
extern int dlasq6(int *i0, int *n0, double *z, int *pp);
FBR_EXPORT int cblas_dlasq6(int i0, int n0, double *z, int *pp) {
    int _i0 = i0;
    int _n0 = n0;
    return dlasq6(&_i0, &_n0, z, pp);
}

/* dlassq */
/* Forward declaration */
extern void dlassq(int *n, double *x, int *incx, double *scale, double *sumsq);
FBR_EXPORT void cblas_dlassq(int n, double *x, int incx, double *scale, double *sumsq) {
    int _n = n;
    int _incx = incx;
    dlassq(&_n, x, &_incx, scale, sumsq);
}

/* dlaswp */
/* Forward declaration */
extern void dlaswp(const int *n, double *A, const int *lda, const int *k1, const int *k2, const int *ipiv, const int *incx);
FBR_EXPORT void cblas_dlaswp(int n, double *A, int lda, int k1, int k2, const int *ipiv, int incx) {
    int _n = n;
    int _lda = lda;
    int _k1 = k1;
    int _k2 = k2;
    int _incx = incx;
    dlaswp(&_n, A, &_lda, &_k1, &_k2, ipiv, &_incx);
}

/* dlatbs */
/* Forward declaration */
extern void dlatbs(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, double *ab, int *ldab, double *x, double *scale, double *cnorm, int *info);
FBR_EXPORT void cblas_dlatbs(char uplo, char trans, char diag, char *normin, int n, int kd, double *ab, int ldab, double *x, double *scale, double cnorm, int *info) {
    char _uplo = uplo;
    char _trans = trans;
    char _diag = diag;
    int _n = n;
    int _kd = kd;
    int _ldab = ldab;
    double _cnorm = cnorm;
    dlatbs(&_uplo, &_trans, &_diag, normin, &_n, &_kd, ab, &_ldab, x, scale, &_cnorm, info);
}

/* dlatdf */
/* Forward declaration */
extern void dlatdf(int *ijob, int *n, double *z, int *ldz, double *rhs, double *rdsum, double *rdscal, int *ipiv, int *jpiv);
FBR_EXPORT void cblas_dlatdf(int *ijob, int n, double *z, int ldz, double *rhs, double *rdsum, double *rdscal, int *ipiv, int *jpiv) {
    int _n = n;
    int _ldz = ldz;
    dlatdf(ijob, &_n, z, &_ldz, rhs, rdsum, rdscal, ipiv, jpiv);
}

/* dlatps */
/* Forward declaration */
extern void dlatps(char *uplo, char *trans, char *diag, char *normin, int *n, double *ap, double *x, double *scale, double *cnorm, int *info);
FBR_EXPORT void cblas_dlatps(char uplo, char trans, char diag, char *normin, int n, double *ap, double *x, double *scale, double cnorm, int *info) {
    char _uplo = uplo;
    char _trans = trans;
    char _diag = diag;
    int _n = n;
    double _cnorm = cnorm;
    dlatps(&_uplo, &_trans, &_diag, normin, &_n, ap, x, scale, &_cnorm, info);
}

/* dlatrd */
/* Forward declaration */
extern void dlatrd(char *uplo, int *n, int *nb, double *a, int *lda, double *e, double *tau, double *w, int *ldw);
FBR_EXPORT void cblas_dlatrd(char uplo, int n, int nb, double *a, int lda, double *e, double *tau, double *w, int *ldw) {
    char _uplo = uplo;
    int _n = n;
    int _nb = nb;
    int _lda = lda;
    dlatrd(&_uplo, &_n, &_nb, a, &_lda, e, tau, w, ldw);
}

/* dlatrs */
/* Forward declaration */
extern void dlatrs(char *uplo, char *trans, char *diag, char *normin, int *n, double *a, int *lda, double *x, double *scale, double *cnorm, int *info);
FBR_EXPORT void cblas_dlatrs(char uplo, char trans, char diag, char *normin, int n, double *a, int lda, double *x, double *scale, double cnorm, int *info) {
    char _uplo = uplo;
    char _trans = trans;
    char _diag = diag;
    int _n = n;
    int _lda = lda;
    double _cnorm = cnorm;
    dlatrs(&_uplo, &_trans, &_diag, normin, &_n, a, &_lda, x, scale, &_cnorm, info);
}

/* dlatrz */
/* Forward declaration */
extern void dlatrz(int *m, int *n, int *l, double *a, int *lda, double *tau, double *work);
FBR_EXPORT void cblas_dlatrz(int m, int n, int l, double *a, int lda, double *tau, double *work) {
    int _m = m;
    int _n = n;
    int _l = l;
    int _lda = lda;
    dlatrz(&_m, &_n, &_l, a, &_lda, tau, work);
}

/* dlauu2 */
/* Forward declaration */
extern void dlauu2(char *uplo, int *n, double *a, int *lda, int *info);
FBR_EXPORT void cblas_dlauu2(char uplo, int n, double *a, int lda, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    dlauu2(&_uplo, &_n, a, &_lda, info);
}

/* dlauum */
/* Forward declaration */
extern void dlauum(char *uplo, int *n, double *a, int *lda, int *info);
FBR_EXPORT void cblas_dlauum(char uplo, int n, double *a, int lda, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    dlauum(&_uplo, &_n, a, &_lda, info);
}

/* dtgex2 */
/* Forward declaration */
extern void dtgex2(int *wantq, int *wantz, int *n, double *a, int *lda, double *b, int *ldb, double *q, int *ldq, double *z, int *ldz, int *j1, int *info);
FBR_EXPORT void cblas_dtgex2(int wantq, int wantz, int n, double *a, int lda, double *b, int ldb, double *q, int ldq, double *z, int ldz, int j1, int *info) {
    int _wantq = wantq;
    int _wantz = wantz;
    int _n = n;
    int _lda = lda;
    int _ldb = ldb;
    int _ldq = ldq;
    int _ldz = ldz;
    int _j1 = j1;
    dtgex2(&_wantq, &_wantz, &_n, a, &_lda, b, &_ldb, q, &_ldq, z, &_ldz, &_j1, info);
}

/* sgbmvx */
/* Forward declaration */
extern void sgbmvx(int *n, int *info);
FBR_EXPORT void cblas_sgbmvx(int n, int *info) {
    int _n = n;
    sgbmvx(&_n, info);
}

/* sgels */
/* Forward declaration */
extern void sgels(char *trans, int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, float *work, int *lwork, int *info);
FBR_EXPORT void cblas_sgels(char trans, int m, int n, int nrhs, float *a, int lda, float *b, int ldb, float *work, int lwork, int *info) {
    char _trans = trans;
    int _m = m;
    int _n = n;
    int _nrhs = nrhs;
    int _lda = lda;
    int _ldb = ldb;
    int _lwork = lwork;
    sgels(&_trans, &_m, &_n, &_nrhs, a, &_lda, b, &_ldb, work, &_lwork, info);
}

/* sgelsy */
/* Forward declaration */
extern void sgelsy(int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, int *jpvt, float *rcond, int *rank, float *work, int *lwork, int *info);
FBR_EXPORT void cblas_sgelsy(int m, int n, int nrhs, float *a, int lda, float *b, int ldb, int *jpvt, float rcond, int *rank, float *work, int lwork, int *info) {
    int _m = m;
    int _n = n;
    int _nrhs = nrhs;
    int _lda = lda;
    int _ldb = ldb;
    float _rcond = rcond;
    int _lwork = lwork;
    sgelsy(&_m, &_n, &_nrhs, a, &_lda, b, &_ldb, jpvt, &_rcond, rank, work, &_lwork, info);
}

/* sla_gbamv */
/* Forward declaration */
extern void sla_gbamv(int *trans, int *m, int *n, int *kl, int *ku, float *alpha, float *ab, int *ldab, float *x, int *incx, float *beta, float *y, int *incy);
FBR_EXPORT void cblas_sla_gbamv(int *trans, int m, int n, int kl, int ku, float alpha, float *ab, int ldab, float *x, int incx, float beta, float *y, int incy) {
    int _m = m;
    int _n = n;
    int _kl = kl;
    int _ku = ku;
    float _alpha = alpha;
    int _ldab = ldab;
    int _incx = incx;
    float _beta = beta;
    int _incy = incy;
    sla_gbamv(trans, &_m, &_n, &_kl, &_ku, &_alpha, ab, &_ldab, x, &_incx, &_beta, y, &_incy);
}

/* slacon */
/* Forward declaration */
extern void slacon(int *n, float *v, float *x, float *est, int *kase);
FBR_EXPORT void cblas_slacon(int n, float *v, float *x, float *est, int *kase) {
    int _n = n;
    slacon(&_n, v, x, est, kase);
}

/* slaeda */
/* Forward declaration */
extern void slaeda(int *n, int *tlvls, int *curlvl, int *curpbm, int *prmptr, int *perm, int *givptr, int *givcol, float *givnum, float *q, int *qptr, float *z, int *zptr, float *work, int *info);
FBR_EXPORT void cblas_slaeda(int n, int *tlvls, int *curlvl, int *curpbm, int *prmptr, int *perm, int *givptr, int *givcol, float *givnum, float *q, int *qptr, float *z, int *zptr, float *work, int *info) {
    int _n = n;
    slaeda(&_n, tlvls, curlvl, curpbm, prmptr, perm, givptr, givcol, givnum, q, qptr, z, zptr, work, info);
}

/* slaein */
/* Forward declaration */
extern void slaein(int *rightv, int *noinit, int *n, float *d, float *e, float *e2, int *m, float *w, float *z, int *ldz, float *b, float *bwk, int *info);
FBR_EXPORT void cblas_slaein(int *rightv, int *noinit, int n, float *d, float *e, float *e2, int m, float *w, float *z, int ldz, float *b, float *bwk, int *info) {
    int _n = n;
    int _m = m;
    int _ldz = ldz;
    slaein(rightv, noinit, &_n, d, e, e2, &_m, w, z, &_ldz, b, bwk, info);
}

/* slaev2 */
/* Forward declaration */
extern void slaev2(float *a, float *b, float *c, float *rt1, float *rt2, float *cs1, float *sn1);
FBR_EXPORT void cblas_slaev2(float *a, float *b, float *c, float *rt1, float *rt2, float *cs1, float *sn1) {
    slaev2(a, b, c, rt1, rt2, cs1, sn1);
}

/* slaexc */
/* Forward declaration */
extern void slaexc(int *wantq, int *n, float *t, int *ldt, float *q, int *ldq, int *j1, int *n1, int *n2, float *work, int *info);
FBR_EXPORT void cblas_slaexc(int wantq, int n, float *t, int ldt, float *q, int ldq, int j1, int n1, int n2, float *work, int *info) {
    int _wantq = wantq;
    int _n = n;
    int _ldt = ldt;
    int _ldq = ldq;
    int _j1 = j1;
    int _n1 = n1;
    int _n2 = n2;
    slaexc(&_wantq, &_n, t, &_ldt, q, &_ldq, &_j1, &_n1, &_n2, work, info);
}

/* slags2 */
/* Forward declaration */
extern void slags2(int *n, float *x, float *y, float *z, int *info);
FBR_EXPORT void cblas_slags2(int n, float *x, float *y, float *z, int *info) {
    int _n = n;
    slags2(&_n, x, y, z, info);
}

/* slagtf */
/* Forward declaration */
extern void slagtf(int *n, float *a, float *lambda, float *b, float *c, float *tol, float *d, int *in, int *info);
FBR_EXPORT void cblas_slagtf(int n, float *a, float *lambda, float *b, float *c, float tol, float *d, int *in, int *info) {
    int _n = n;
    float _tol = tol;
    slagtf(&_n, a, lambda, b, c, &_tol, d, in, info);
}

/* slagtm */
/* Forward declaration */
extern void slagtm(char *trans, int *n, int *nrhs, float *alpha, float *dl, float *d, float *du, float *x, int *ldx, float *beta, float *b, int *ldb);
FBR_EXPORT void cblas_slagtm(char trans, int n, int nrhs, float alpha, float *dl, float *d, float *du, float *x, int *ldx, float beta, float *b, int ldb) {
    char _trans = trans;
    int _n = n;
    int _nrhs = nrhs;
    float _alpha = alpha;
    float _beta = beta;
    int _ldb = ldb;
    slagtm(&_trans, &_n, &_nrhs, &_alpha, dl, d, du, x, ldx, &_beta, b, &_ldb);
}

/* slagts */
/* Forward declaration */
extern void slagts(int *job, int *n, float *a, float *b, float *c, float *d, int *in, float *y, float *tol, int *info);
FBR_EXPORT void cblas_slagts(int *job, int n, float *a, float *b, float *c, float *d, int *in, float *y, float tol, int *info) {
    int _n = n;
    float _tol = tol;
    slagts(job, &_n, a, b, c, d, in, y, &_tol, info);
}

/* slagv2 */
/* Forward declaration */
extern void slagv2(int *n, float *x, float *y, float *z, int *info);
FBR_EXPORT void cblas_slagv2(int n, float *x, float *y, float *z, int *info) {
    int _n = n;
    slagv2(&_n, x, y, z, info);
}

/* slaic1 */
/* Forward declaration */
extern void slaic1(int *n, float *x, float *y, float *z, int *info);
FBR_EXPORT void cblas_slaic1(int n, float *x, float *y, float *z, int *info) {
    int _n = n;
    slaic1(&_n, x, y, z, info);
}

/* slangb */
/* Forward declaration */
extern float slangb(char *norm, char *uplo, int *n, float *a, int *lda);
FBR_EXPORT float cblas_slangb(char norm, char uplo, int n, float *a, int lda) {
    char _norm = norm;
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    return slangb(&_norm, &_uplo, &_n, a, &_lda);
}

/* slangt */
/* Forward declaration */
extern float slangt_(char *norm, int *n, float *dl, float *d, float *du);
FBR_EXPORT float cblas_slangt(char norm, int n, float *dl, float *d, float *du) {
    char _norm = norm;
    int _n = n;
    return slangt_(&_norm, &_n, dl, d, du);
}

/* slansb */
/* Forward declaration */
extern float slansb(char *norm, char *uplo, int *n, int *k, float *ab, int *ldab, float *work);
FBR_EXPORT float cblas_slansb(char norm, char uplo, int n, int k, float *ab, int ldab, float *work) {
    char _norm = norm;
    char _uplo = uplo;
    int _n = n;
    int _k = k;
    int _ldab = ldab;
    return slansb(&_norm, &_uplo, &_n, &_k, ab, &_ldab, work);
}

/* slansp */
/* Forward declaration */
extern float slansp(char *norm, char *uplo, int *n, float *ap, float *work);
FBR_EXPORT float cblas_slansp(char norm, char uplo, int n, float *ap, float *work) {
    char _norm = norm;
    char _uplo = uplo;
    int _n = n;
    return slansp(&_norm, &_uplo, &_n, ap, work);
}

/* slanst */
/* Forward declaration */
extern float slanst_(char *norm, int *n, float *d, float *e);
FBR_EXPORT float cblas_slanst(char norm, int n, float *d, float *e) {
    char _norm = norm;
    int _n = n;
    return slanst_(&_norm, &_n, d, e);
}

/* slantb */
/* Forward declaration */
extern float slantb(char *norm, char *uplo, int *n, float *a, int *lda);
FBR_EXPORT float cblas_slantb(char norm, char uplo, int n, float *a, int lda) {
    char _norm = norm;
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    return slantb(&_norm, &_uplo, &_n, a, &_lda);
}

/* slantp */
/* Forward declaration */
extern float slantp(char *norm, char *uplo, int *n, float *a, int *lda);
FBR_EXPORT float cblas_slantp(char norm, char uplo, int n, float *a, int lda) {
    char _norm = norm;
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    return slantp(&_norm, &_uplo, &_n, a, &_lda);
}

/* slapmt */
/* Forward declaration */
extern void slapmt(int *forwrd, int *m, int *n, float *x, int *ldx, int *k);
FBR_EXPORT void cblas_slapmt(int *forwrd, int m, int n, float *x, int *ldx, int k) {
    int _m = m;
    int _n = n;
    int _k = k;
    slapmt(forwrd, &_m, &_n, x, ldx, &_k);
}

/* slapy2 */
/* Forward declaration */
extern float slapy2(float *x, float *y);
FBR_EXPORT float cblas_slapy2(float *x, float *y) {
    return slapy2(x, y);
}

/* slapy3 */
/* Forward declaration */
extern float slapy3(float *x, float *y, float *z);
FBR_EXPORT float cblas_slapy3(float *x, float *y, float *z) {
    return slapy3(x, y, z);
}

/* slaqgb */
/* Forward declaration */
extern void slaqgb(int *m, int *n, int *kl, int *ku, float *ab, int *ldab, float *r, float *c, float *rowcnd, float *colcnd, float *amax, char *equed);
FBR_EXPORT void cblas_slaqgb(int m, int n, int kl, int ku, float *ab, int ldab, float *r, float *c, float *rowcnd, float *colcnd, float *amax, char equed) {
    int _m = m;
    int _n = n;
    int _kl = kl;
    int _ku = ku;
    int _ldab = ldab;
    char _equed = equed;
    slaqgb(&_m, &_n, &_kl, &_ku, ab, &_ldab, r, c, rowcnd, colcnd, amax, &_equed);
}

/* slaqp2 */
/* Forward declaration */
extern void slaqp2(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed);
FBR_EXPORT void cblas_slaqp2(char uplo, int n, float *a, int lda, float *s, float *scond, float *amax, char equed) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    char _equed = equed;
    slaqp2(&_uplo, &_n, a, &_lda, s, scond, amax, &_equed);
}

/* slaqr0 */
/* Forward declaration */
extern void slaqr0(int *wantt, int *wantz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *wr, float *wi, int *iloz, int *ihiz, float *z, int *ldz, float *work, int *lwork, int *info);
FBR_EXPORT void cblas_slaqr0(int *wantt, int wantz, int n, int ilo, int ihi, float *h, int ldh, float *wr, float *wi, int *iloz, int *ihiz, float *z, int ldz, float *work, int lwork, int *info) {
    int _wantz = wantz;
    int _n = n;
    int _ilo = ilo;
    int _ihi = ihi;
    int _ldh = ldh;
    int _ldz = ldz;
    int _lwork = lwork;
    slaqr0(wantt, &_wantz, &_n, &_ilo, &_ihi, h, &_ldh, wr, wi, iloz, ihiz, z, &_ldz, work, &_lwork, info);
}

/* slaqr1 */
/* Forward declaration */
extern void slaqr1(int *n, float *h, int *ldh, float *sr, float *si, float *cr, float *ci);
FBR_EXPORT void cblas_slaqr1(int n, float *h, int ldh, float *sr, float *si, float *cr, float *ci) {
    int _n = n;
    int _ldh = ldh;
    slaqr1(&_n, h, &_ldh, sr, si, cr, ci);
}

/* slaqr2 */
/* Forward declaration */
extern void slaqr2(int *wantz, int *n, int *ktop, int *kbot, int *nw, float *h, int *ldh, int *iloz, int *ihiz, float *z, int *ldz, int *ns, int *nd, float *sr, float *si, float *w, int *ldw, float *a, int *lda, int *ldb, float *b, int *ldb_b, float *work, int *lwork);
FBR_EXPORT void cblas_slaqr2(int wantz, int n, int ktop, int kbot, int *nw, float *h, int ldh, int *iloz, int *ihiz, float *z, int ldz, int *ns, int *nd, float *sr, float *si, float *w, int *ldw, float *a, int lda, int ldb, float *b, int *ldb_b, float *work, int lwork) {
    int _wantz = wantz;
    int _n = n;
    int _ktop = ktop;
    int _kbot = kbot;
    int _ldh = ldh;
    int _ldz = ldz;
    int _lda = lda;
    int _ldb = ldb;
    int _lwork = lwork;
    slaqr2(&_wantz, &_n, &_ktop, &_kbot, nw, h, &_ldh, iloz, ihiz, z, &_ldz, ns, nd, sr, si, w, ldw, a, &_lda, &_ldb, b, ldb_b, work, &_lwork);
}

/* slaqsb */
/* Forward declaration */
extern void slaqsb(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed);
FBR_EXPORT void cblas_slaqsb(char uplo, int n, float *a, int lda, float *s, float *scond, float *amax, char equed) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    char _equed = equed;
    slaqsb(&_uplo, &_n, a, &_lda, s, scond, amax, &_equed);
}

/* slaqsp */
/* Forward declaration */
extern void slaqsp(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed);
FBR_EXPORT void cblas_slaqsp(char uplo, int n, float *a, int lda, float *s, float *scond, float *amax, char equed) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    char _equed = equed;
    slaqsp(&_uplo, &_n, a, &_lda, s, scond, amax, &_equed);
}

/* slar1v */
/* Forward declaration */
extern void slar1v(int *n, int *b1, int *bn, float *lamb, float *d, float *l, float *ld, float *lld, float *pivmin, float *gaptol, float *z, int *wantnc, int *negcnt, float *ztz, float *mingma, int *r, int *isuppz, float *work);
FBR_EXPORT void cblas_slar1v(int n, int *b1, int *bn, float *lamb, float *d, float *l, float *ld, float *lld, float *pivmin, float *gaptol, float *z, int *wantnc, int *negcnt, float *ztz, float *mingma, int *r, int *isuppz, float *work) {
    int _n = n;
    slar1v(&_n, b1, bn, lamb, d, l, ld, lld, pivmin, gaptol, z, wantnc, negcnt, ztz, mingma, r, isuppz, work);
}

/* slar2v */
/* Forward declaration */
extern void slar2v(int *n, float *x, int *incx, float *y, int *incy, float *c, float *s, int *incc);
FBR_EXPORT void cblas_slar2v(int n, float *x, int incx, float *y, int incy, float *c, float *s, int *incc) {
    int _n = n;
    int _incx = incx;
    int _incy = incy;
    slar2v(&_n, x, &_incx, y, &_incy, c, s, incc);
}

/* slarge */
/* Forward declaration */
extern void slarge(int *n, float *a, int *lda, int *iseed, float *work, int *info);
FBR_EXPORT void cblas_slarge(int n, float *a, int lda, int *iseed, float *work, int *info) {
    int _n = n;
    int _lda = lda;
    slarge(&_n, a, &_lda, iseed, work, info);
}

/* slarnv */
/* Forward declaration */
extern void slarnv(int *idist, unsigned int *iseed, int *n, float *x);
FBR_EXPORT void cblas_slarnv(int *idist, unsigned int *iseed, int n, float *x) {
    int _n = n;
    slarnv(idist, iseed, &_n, x);
}

/* slarra */
/* Forward declaration */
extern void slarra(int *n, float *d, float *e, float *e2, int *spltpnt, float *rtol1, float *rtol2);
FBR_EXPORT void cblas_slarra(int n, float *d, float *e, float *e2, int *spltpnt, float *rtol1, float *rtol2) {
    int _n = n;
    slarra(&_n, d, e, e2, spltpnt, rtol1, rtol2);
}

/* slarrb */
/* Forward declaration */
extern void slarrb(int *n, float *d, float *lld, int *ifirst, int *ilast, float *rtol1, float *rtol2, int *offset, float *w, float *wgap, float *werr, float *work, int *iwork, float *pivmin, float *spdiam, int *twist, int *info);
FBR_EXPORT void cblas_slarrb(int n, float *d, float *lld, int *ifirst, int *ilast, float *rtol1, float *rtol2, int *offset, float *w, float *wgap, float *werr, float *work, int *iwork, float *pivmin, float *spdiam, int *twist, int *info) {
    int _n = n;
    slarrb(&_n, d, lld, ifirst, ilast, rtol1, rtol2, offset, w, wgap, werr, work, iwork, pivmin, spdiam, twist, info);
}

/* slarrc */
/* Forward declaration */
extern void slarrc(char *jobt, int *n, float *vl, float *vu, float *d, float *e, float *pivmin, int *isplit, int *m, int *tlmax, float *lam, int *iwork, int *info);
FBR_EXPORT void cblas_slarrc(char *jobt, int n, float *vl, float *vu, float *d, float *e, float *pivmin, int *isplit, int m, int *tlmax, float *lam, int *iwork, int *info) {
    int _n = n;
    int _m = m;
    slarrc(jobt, &_n, vl, vu, d, e, pivmin, isplit, &_m, tlmax, lam, iwork, info);
}

/* slarrd */
/* Forward declaration */
extern void slarrd(char *range, char *order, int *n, float *vl, float *vu, int *il, int *iu, float *gers, float *reltol, float *d, float *e, float *e2, float *pivmin, int *nsplit, int *isplit, int *m, float *w, float *werr, float *wl, float *wu, int *iblock, int *indexw, float *work, int *iwork, int *info);
FBR_EXPORT void cblas_slarrd(char range, char order, int n, float *vl, float *vu, int il, int iu, float *gers, float *reltol, float *d, float *e, float *e2, float *pivmin, int nsplit, int *isplit, int m, float *w, float *werr, float *wl, float *wu, int *iblock, int *indexw, float *work, int *iwork, int *info) {
    char _range = range;
    char _order = order;
    int _n = n;
    int _il = il;
    int _iu = iu;
    int _nsplit = nsplit;
    int _m = m;
    slarrd(&_range, &_order, &_n, vl, vu, &_il, &_iu, gers, reltol, d, e, e2, pivmin, &_nsplit, isplit, &_m, w, werr, wl, wu, iblock, indexw, work, iwork, info);
}

/* slarre */
/* Forward declaration */
extern void slarre(char *range, int *n, float *vl, float *vu, int *il, int *iu, float *d, float *e, float *e2, float *rtol1, float *rtol2, float *spltol, int *nsplit, int *isplit, int *m, float *w, float *werr, float *wgap, int *iblock, int *indexw, float *gers, float *pivmin, float *work, int *iwork, int *info);
FBR_EXPORT void cblas_slarre(char range, int n, float *vl, float *vu, int il, int iu, float *d, float *e, float *e2, float *rtol1, float *rtol2, float *spltol, int nsplit, int *isplit, int m, float *w, float *werr, float *wgap, int *iblock, int *indexw, float *gers, float *pivmin, float *work, int *iwork, int *info) {
    char _range = range;
    int _n = n;
    int _il = il;
    int _iu = iu;
    int _nsplit = nsplit;
    int _m = m;
    slarre(&_range, &_n, vl, vu, &_il, &_iu, d, e, e2, rtol1, rtol2, spltol, &_nsplit, isplit, &_m, w, werr, wgap, iblock, indexw, gers, pivmin, work, iwork, info);
}

/* slas2 */
/* Forward declaration */
extern void slas2(float *a, float *b, float *c, float *rt1, float *rt2);
FBR_EXPORT void cblas_slas2(float *a, float *b, float *c, float *rt1, float *rt2) {
    slas2(a, b, c, rt1, rt2);
}

/* slasd5 */
/* Forward declaration */
extern void slasd5(int *i, float *d, float *z, float *delta, float *rho, float *dsigma, float *work);
FBR_EXPORT void cblas_slasd5(int i, float *d, float *z, float *delta, float *rho, float *dsigma, float *work) {
    int _i = i;
    slasd5(&_i, d, z, delta, rho, dsigma, work);
}

/* slasd6 */
/* Forward declaration */
extern void slasd6(int *icompq, int *nl, int *nr, int *sqre, float *d, float *vf, float *vl, float *alpha, float *beta, int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, float *givnum, int *ldgnum, float *poles, float *difl, float *difr, float *z, int *k, float *c, float *s, float *work, int *iwork, int *info);
FBR_EXPORT void cblas_slasd6(int *icompq, int *nl, int *nr, int *sqre, float *d, float *vf, float *vl, float alpha, float beta, int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, float *givnum, int *ldgnum, float *poles, float *difl, float *difr, float *z, int k, float *c, float *s, float *work, int *iwork, int *info) {
    float _alpha = alpha;
    float _beta = beta;
    int _k = k;
    slasd6(icompq, nl, nr, sqre, d, vf, vl, &_alpha, &_beta, idxq, perm, givptr, givcol, ldgcol, givnum, ldgnum, poles, difl, difr, z, &_k, c, s, work, iwork, info);
}

/* slasd7 */
/* Forward declaration */
extern void slasd7(int *icompq, int *nl, int *nr, int *sqre, int *k, float *d, float *z, float *zw, int *dsigma, float *w, float *ww, int *perm, int *givptr, int *givcol, int *ldgcol, float *givnum, int *ldgnum, int *info);
FBR_EXPORT void cblas_slasd7(int *icompq, int *nl, int *nr, int *sqre, int k, float *d, float *z, float *zw, int *dsigma, float *w, float *ww, int *perm, int *givptr, int *givcol, int *ldgcol, float *givnum, int *ldgnum, int *info) {
    int _k = k;
    slasd7(icompq, nl, nr, sqre, &_k, d, z, zw, dsigma, w, ww, perm, givptr, givcol, ldgcol, givnum, ldgnum, info);
}

/* slasd8 */
/* Forward declaration */
extern void slasd8(int *icompq, int *k, float *d, float *z, float *vf, float *vl, float *difl, float *difr, int *lddifr, float *dsigma, float *work, int *info);
FBR_EXPORT void cblas_slasd8(int *icompq, int k, float *d, float *z, float *vf, float *vl, float *difl, float *difr, int *lddifr, float *dsigma, float *work, int *info) {
    int _k = k;
    slasd8(icompq, &_k, d, z, vf, vl, difl, difr, lddifr, dsigma, work, info);
}

/* slaset */
/* Forward declaration */
extern void slaset(char *uplo, int *m, int *n, float *alpha, float *beta, float *a, int *lda);
FBR_EXPORT void cblas_slaset(char uplo, int m, int n, float alpha, float beta, float *a, int lda) {
    char _uplo = uplo;
    int _m = m;
    int _n = n;
    float _alpha = alpha;
    float _beta = beta;
    int _lda = lda;
    slaset(&_uplo, &_m, &_n, &_alpha, &_beta, a, &_lda);
}

/* slasq4 */
/* Forward declaration */
extern void slasq4(int *i0, int *n0, float *z, int *pp, int *n0in, float *dmin, float *dmin1, float *dmin2, float *dn, float *dn1, float *dn2, float *tau, int *ttype, float *g);
FBR_EXPORT void cblas_slasq4(int i0, int n0, float *z, int *pp, int *n0in, float *dmin, float *dmin1, float *dmin2, float *dn, float *dn1, float *dn2, float *tau, int *ttype, float *g) {
    int _i0 = i0;
    int _n0 = n0;
    slasq4(&_i0, &_n0, z, pp, n0in, dmin, dmin1, dmin2, dn, dn1, dn2, tau, ttype, g);
}

/* slasq5 */
/* Forward declaration */
extern void slasq5(int *i0, int *n0, float *z, int *pp, float *tau, float *sigma, float *dmin, float *dmin1, float *dmin2, float *dn, float *dnm1, float *dnm2, int *ieee);
FBR_EXPORT void cblas_slasq5(int i0, int n0, float *z, int *pp, float *tau, float sigma, float *dmin, float *dmin1, float *dmin2, float *dn, float *dnm1, float *dnm2, int *ieee) {
    int _i0 = i0;
    int _n0 = n0;
    float _sigma = sigma;
    slasq5(&_i0, &_n0, z, pp, tau, &_sigma, dmin, dmin1, dmin2, dn, dnm1, dnm2, ieee);
}

/* slasq6 */
/* Forward declaration */
extern int slasq6(int *i0, int *n0, float *z, int *pp);
FBR_EXPORT int cblas_slasq6(int i0, int n0, float *z, int *pp) {
    int _i0 = i0;
    int _n0 = n0;
    return slasq6(&_i0, &_n0, z, pp);
}

/* slassq */
/* Forward declaration */
extern void slassq(int *n, float *x, int *incx, float *scale, float *sumsq);
FBR_EXPORT void cblas_slassq(int n, float *x, int incx, float *scale, float *sumsq) {
    int _n = n;
    int _incx = incx;
    slassq(&_n, x, &_incx, scale, sumsq);
}

/* slaswp */
/* Forward declaration */
extern void slaswp(const int *n, float *A, const int *lda, const int *k1, const int *k2, const int *ipiv, const int *incx);
FBR_EXPORT void cblas_slaswp(int n, float *A, int lda, int k1, int k2, const int *ipiv, int incx) {
    int _n = n;
    int _lda = lda;
    int _k1 = k1;
    int _k2 = k2;
    int _incx = incx;
    slaswp(&_n, A, &_lda, &_k1, &_k2, ipiv, &_incx);
}

/* slatbs */
/* Forward declaration */
extern void slatbs(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, float *ab, int *ldab, float *x, float *scale, float *cnorm, int *info);
FBR_EXPORT void cblas_slatbs(char uplo, char trans, char diag, char *normin, int n, int kd, float *ab, int ldab, float *x, float *scale, float cnorm, int *info) {
    char _uplo = uplo;
    char _trans = trans;
    char _diag = diag;
    int _n = n;
    int _kd = kd;
    int _ldab = ldab;
    float _cnorm = cnorm;
    slatbs(&_uplo, &_trans, &_diag, normin, &_n, &_kd, ab, &_ldab, x, scale, &_cnorm, info);
}

/* slatdf */
/* Forward declaration */
extern void slatdf(int *ijob, int *n, float *z, int *ldz, float *rhs, float *rdsum, float *rdscal, int *ipiv, int *jpiv);
FBR_EXPORT void cblas_slatdf(int *ijob, int n, float *z, int ldz, float *rhs, float *rdsum, float *rdscal, int *ipiv, int *jpiv) {
    int _n = n;
    int _ldz = ldz;
    slatdf(ijob, &_n, z, &_ldz, rhs, rdsum, rdscal, ipiv, jpiv);
}

/* slatps */
/* Forward declaration */
extern void slatps(char *uplo, char *trans, char *diag, char *normin, int *n, float *ap, float *x, float *scale, float *cnorm, int *info);
FBR_EXPORT void cblas_slatps(char uplo, char trans, char diag, char *normin, int n, float *ap, float *x, float *scale, float cnorm, int *info) {
    char _uplo = uplo;
    char _trans = trans;
    char _diag = diag;
    int _n = n;
    float _cnorm = cnorm;
    slatps(&_uplo, &_trans, &_diag, normin, &_n, ap, x, scale, &_cnorm, info);
}

/* slatrd */
/* Forward declaration */
extern void slatrd(char *uplo, int *n, int *nb, float *a, int *lda, float *e, float *tau, float *w, int *ldw);
FBR_EXPORT void cblas_slatrd(char uplo, int n, int nb, float *a, int lda, float *e, float *tau, float *w, int *ldw) {
    char _uplo = uplo;
    int _n = n;
    int _nb = nb;
    int _lda = lda;
    slatrd(&_uplo, &_n, &_nb, a, &_lda, e, tau, w, ldw);
}

/* slatrs */
/* Forward declaration */
extern void slatrs(char *uplo, char *trans, char *diag, char *normin, int *n, float *a, int *lda, float *x, float *scale, float *cnorm, int *info);
FBR_EXPORT void cblas_slatrs(char uplo, char trans, char diag, char *normin, int n, float *a, int lda, float *x, float *scale, float cnorm, int *info) {
    char _uplo = uplo;
    char _trans = trans;
    char _diag = diag;
    int _n = n;
    int _lda = lda;
    float _cnorm = cnorm;
    slatrs(&_uplo, &_trans, &_diag, normin, &_n, a, &_lda, x, scale, &_cnorm, info);
}

/* slatrz */
/* Forward declaration */
extern void slatrz(int *m, int *n, int *l, float *a, int *lda, float *tau, float *work);
FBR_EXPORT void cblas_slatrz(int m, int n, int l, float *a, int lda, float *tau, float *work) {
    int _m = m;
    int _n = n;
    int _l = l;
    int _lda = lda;
    slatrz(&_m, &_n, &_l, a, &_lda, tau, work);
}

/* slauu2 */
/* Forward declaration */
extern void slauu2(char *uplo, int *n, float *a, int *lda, int *info);
FBR_EXPORT void cblas_slauu2(char uplo, int n, float *a, int lda, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    slauu2(&_uplo, &_n, a, &_lda, info);
}

/* slauum */
/* Forward declaration */
extern void slauum(char *uplo, int *n, float *a, int *lda, int *info);
FBR_EXPORT void cblas_slauum(char uplo, int n, float *a, int lda, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    slauum(&_uplo, &_n, a, &_lda, info);
}

/* stgex2 */
/* Forward declaration */
extern void stgex2(int *wantq, int *wantz, int *n, float *a, int *lda, float *b, int *ldb, float *q, int *ldq, float *z, int *ldz, int *j1, int *info);
FBR_EXPORT void cblas_stgex2(int wantq, int wantz, int n, float *a, int lda, float *b, int ldb, float *q, int ldq, float *z, int ldz, int j1, int *info) {
    int _wantq = wantq;
    int _wantz = wantz;
    int _n = n;
    int _lda = lda;
    int _ldb = ldb;
    int _ldq = ldq;
    int _ldz = ldz;
    int _j1 = j1;
    stgex2(&_wantq, &_wantz, &_n, a, &_lda, b, &_ldb, q, &_ldq, z, &_ldz, &_j1, info);
}

/* zdrscl */
/* Forward declaration */
extern void zdrscl(int *n, double *x, int *incx, double *y, int *incy, double *c, double *s, int *incc);
FBR_EXPORT void cblas_zdrscl(int n, double *x, int incx, double *y, int incy, double *c, double *s, int *incc) {
    int _n = n;
    int _incx = incx;
    int _incy = incy;
    zdrscl(&_n, x, &_incx, y, &_incy, c, s, incc);
}

/* zgelsy */
/* Forward declaration */
extern void zgelsy(int *m, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb, int *jpvt, double _Complex *rcond, int *rank, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void cblas_zgelsy(int m, int n, int nrhs, double _Complex *a, int lda, double _Complex *b, int ldb, int *jpvt, double _Complex *rcond, int *rank, double _Complex *work, int lwork, int *info) {
    int _m = m;
    int _n = n;
    int _nrhs = nrhs;
    int _lda = lda;
    int _ldb = ldb;
    int _lwork = lwork;
    zgelsy(&_m, &_n, &_nrhs, a, &_lda, b, &_ldb, jpvt, rcond, rank, work, &_lwork, info);
}

/* zla_gbamv */
/* Forward declaration */
extern void zla_gbamv(int *trans, int *m, int *n, int *kl, int *ku, double *alpha, double _Complex *ab, int *ldab, double _Complex *x, int *incx, double *beta, double *y, int *incy);
FBR_EXPORT void cblas_zla_gbamv(int *trans, int m, int n, int kl, int ku, double alpha, double _Complex *ab, int ldab, double _Complex *x, int incx, double beta, double *y, int incy) {
    int _m = m;
    int _n = n;
    int _kl = kl;
    int _ku = ku;
    double _alpha = alpha;
    int _ldab = ldab;
    int _incx = incx;
    double _beta = beta;
    int _incy = incy;
    zla_gbamv(trans, &_m, &_n, &_kl, &_ku, &_alpha, ab, &_ldab, x, &_incx, &_beta, y, &_incy);
}

/* zlacgv */
/* Forward declaration */
extern void zlacgv_(int *n, double _Complex *x, int *incx);
FBR_EXPORT void cblas_zlacgv(int n, double _Complex *x, int incx) {
    int _n = n;
    int _incx = incx;
    zlacgv_(&_n, x, &_incx);
}

/* zlacrm */
/* Forward declaration */
extern void zlacrm(int *m, int *n, double _Complex *a, int *lda, double *b, int *ldb, double _Complex *c, int *ldc);
FBR_EXPORT void cblas_zlacrm(int m, int n, double _Complex *a, int lda, double *b, int ldb, double _Complex *c, int ldc) {
    int _m = m;
    int _n = n;
    int _lda = lda;
    int _ldb = ldb;
    int _ldc = ldc;
    zlacrm(&_m, &_n, a, &_lda, b, &_ldb, c, &_ldc);
}

/* zlacrt */
/* Forward declaration */
extern void zlacrt(int *n, double _Complex *x, int *incx, double _Complex *y, int *incy);
FBR_EXPORT void cblas_zlacrt(int n, double _Complex *x, int incx, double _Complex *y, int incy) {
    int _n = n;
    int _incx = incx;
    int _incy = incy;
    zlacrt(&_n, x, &_incx, y, &_incy);
}

/* zlaein */
/* Forward declaration */
extern void zlaein(int *n, double _Complex *x, double _Complex *y, double _Complex *z, int *info);
FBR_EXPORT void cblas_zlaein(int n, double _Complex *x, double _Complex *y, double _Complex *z, int *info) {
    int _n = n;
    zlaein(&_n, x, y, z, info);
}

/* zlaesy */
/* Forward declaration */
extern void zlaesy(int *n, double _Complex *x, double _Complex *y, double _Complex *z, int *info);
FBR_EXPORT void cblas_zlaesy(int n, double _Complex *x, double _Complex *y, double _Complex *z, int *info) {
    int _n = n;
    zlaesy(&_n, x, y, z, info);
}

/* zlaexc */
/* Forward declaration */
extern void zlaexc(int *n, double _Complex *x, double _Complex *y, double _Complex *z, int *info);
FBR_EXPORT void cblas_zlaexc(int n, double _Complex *x, double _Complex *y, double _Complex *z, int *info) {
    int _n = n;
    zlaexc(&_n, x, y, z, info);
}

/* zlags2 */
/* Forward declaration */
extern void zlags2(int *n, double _Complex *x, double _Complex *y, double _Complex *z, int *info);
FBR_EXPORT void cblas_zlags2(int n, double _Complex *x, double _Complex *y, double _Complex *z, int *info) {
    int _n = n;
    zlags2(&_n, x, y, z, info);
}

/* zlagtf */
/* Forward declaration */
extern void zlagtf(int *n, double _Complex *a, double _Complex *lambda, double _Complex *b, double _Complex *c, double _Complex *tol, double _Complex *d, int *in, int *info);
FBR_EXPORT void cblas_zlagtf(int n, double _Complex *a, double _Complex *lambda, double _Complex *b, double _Complex *c, double _Complex *tol, double _Complex *d, int *in, int *info) {
    int _n = n;
    zlagtf(&_n, a, lambda, b, c, tol, d, in, info);
}

/* zlagtm */
/* Forward declaration */
extern void zlagtm(char *trans, int *n, int *nrhs, double _Complex *alpha, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *x, int *ldx, double _Complex *beta, double _Complex *b, int *ldb);
FBR_EXPORT void cblas_zlagtm(char trans, int n, int nrhs, double _Complex *alpha, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *x, int *ldx, double _Complex *beta, double _Complex *b, int ldb) {
    char _trans = trans;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    zlagtm(&_trans, &_n, &_nrhs, alpha, dl, d, du, x, ldx, beta, b, &_ldb);
}

/* zlagts */
/* Forward declaration */
extern void zlagts(int *job, int *n, double _Complex *a, double _Complex *b, double _Complex *c, double _Complex *d, int *in, double _Complex *y, double _Complex *tol, int *info);
FBR_EXPORT void cblas_zlagts(int *job, int n, double _Complex *a, double _Complex *b, double _Complex *c, double _Complex *d, int *in, double _Complex *y, double _Complex *tol, int *info) {
    int _n = n;
    zlagts(job, &_n, a, b, c, d, in, y, tol, info);
}

/* zlagv2 */
/* Forward declaration */
extern void zlagv2(int *n, double _Complex *x, double _Complex *y, double _Complex *z, int *info);
FBR_EXPORT void cblas_zlagv2(int n, double _Complex *x, double _Complex *y, double _Complex *z, int *info) {
    int _n = n;
    zlagv2(&_n, x, y, z, info);
}

/* zlahrd */
/* Forward declaration */
extern void zlahrd(int *n, int *k, int *nb, double _Complex *a, int *lda, double _Complex *tau, double _Complex *t, int *ldt, double _Complex *y, int *ldy);
FBR_EXPORT void cblas_zlahrd(int n, int k, int nb, double _Complex *a, int lda, double _Complex *tau, double _Complex *t, int ldt, double _Complex *y, int *ldy) {
    int _n = n;
    int _k = k;
    int _nb = nb;
    int _lda = lda;
    int _ldt = ldt;
    zlahrd(&_n, &_k, &_nb, a, &_lda, tau, t, &_ldt, y, ldy);
}

/* zlaic1 */
/* Forward declaration */
extern void zlaic1(int *n, double _Complex *x, double _Complex *y, double _Complex *z, int *info);
FBR_EXPORT void cblas_zlaic1(int n, double _Complex *x, double _Complex *y, double _Complex *z, int *info) {
    int _n = n;
    zlaic1(&_n, x, y, z, info);
}

/* zlangb */
/* Forward declaration */
extern double zlangb(char *norm, char *uplo, int *n, double _Complex *a, int *lda);
FBR_EXPORT double cblas_zlangb(char norm, char uplo, int n, double _Complex *a, int lda) {
    char _norm = norm;
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    return zlangb(&_norm, &_uplo, &_n, a, &_lda);
}

/* zlangt */
/* Forward declaration */
extern double zlangt_(char *norm, int *n, double _Complex *dl, double _Complex *d, double _Complex *du);
FBR_EXPORT double cblas_zlangt(char norm, int n, double _Complex *dl, double _Complex *d, double _Complex *du) {
    char _norm = norm;
    int _n = n;
    return zlangt_(&_norm, &_n, dl, d, du);
}

/* zlanhb */
/* Forward declaration */
extern double zlanhb(char *norm, char *uplo, int *n, int *k, double _Complex *ab, int *ldab, double *work);
FBR_EXPORT double cblas_zlanhb(char norm, char uplo, int n, int k, double _Complex *ab, int ldab, double *work) {
    char _norm = norm;
    char _uplo = uplo;
    int _n = n;
    int _k = k;
    int _ldab = ldab;
    return zlanhb(&_norm, &_uplo, &_n, &_k, ab, &_ldab, work);
}

/* zlanhp */
/* Forward declaration */
extern double zlanhp(char *norm, char *uplo, int *n, double _Complex *ap, double *work);
FBR_EXPORT double cblas_zlanhp(char norm, char uplo, int n, double _Complex *ap, double *work) {
    char _norm = norm;
    char _uplo = uplo;
    int _n = n;
    return zlanhp(&_norm, &_uplo, &_n, ap, work);
}

/* zlanhs */
/* Forward declaration */
extern double zlanhs(char *norm, int *n, double _Complex *a, int *lda, double *work);
FBR_EXPORT double cblas_zlanhs(char norm, int n, double _Complex *a, int lda, double *work) {
    char _norm = norm;
    int _n = n;
    int _lda = lda;
    return zlanhs(&_norm, &_n, a, &_lda, work);
}

/* zlansb */
/* Forward declaration */
extern double zlansb(char *norm, char *uplo, int *n, int *k, double _Complex *ab, int *ldab, double *work);
FBR_EXPORT double cblas_zlansb(char norm, char uplo, int n, int k, double _Complex *ab, int ldab, double *work) {
    char _norm = norm;
    char _uplo = uplo;
    int _n = n;
    int _k = k;
    int _ldab = ldab;
    return zlansb(&_norm, &_uplo, &_n, &_k, ab, &_ldab, work);
}

/* zlansp */
/* Forward declaration */
extern double zlansp(char *norm, char *uplo, int *n, double _Complex *ap, double *work);
FBR_EXPORT double cblas_zlansp(char norm, char uplo, int n, double _Complex *ap, double *work) {
    char _norm = norm;
    char _uplo = uplo;
    int _n = n;
    return zlansp(&_norm, &_uplo, &_n, ap, work);
}

/* zlantb */
/* Forward declaration */
extern double zlantb(char *norm, char *uplo, int *n, double _Complex *a, int *lda);
FBR_EXPORT double cblas_zlantb(char norm, char uplo, int n, double _Complex *a, int lda) {
    char _norm = norm;
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    return zlantb(&_norm, &_uplo, &_n, a, &_lda);
}

/* zlantp */
/* Forward declaration */
extern double zlantp(char *norm, char *uplo, int *n, double _Complex *a, int *lda);
FBR_EXPORT double cblas_zlantp(char norm, char uplo, int n, double _Complex *a, int lda) {
    char _norm = norm;
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    return zlantp(&_norm, &_uplo, &_n, a, &_lda);
}

/* zlapmt */
/* Forward declaration */
extern void zlapmt(int *forwrd, int *m, int *n, double _Complex *x, int *ldx, int *k);
FBR_EXPORT void cblas_zlapmt(int *forwrd, int m, int n, double _Complex *x, int *ldx, int k) {
    int _m = m;
    int _n = n;
    int _k = k;
    zlapmt(forwrd, &_m, &_n, x, ldx, &_k);
}

/* zlaqgb */
/* Forward declaration */
extern void zlaqgb(int *m, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, double *r, double *c, double *rowcnd, double *colcnd, double *amax, char *equed);
FBR_EXPORT void cblas_zlaqgb(int m, int n, int kl, int ku, double _Complex *ab, int ldab, double *r, double *c, double *rowcnd, double *colcnd, double *amax, char equed) {
    int _m = m;
    int _n = n;
    int _kl = kl;
    int _ku = ku;
    int _ldab = ldab;
    char _equed = equed;
    zlaqgb(&_m, &_n, &_kl, &_ku, ab, &_ldab, r, c, rowcnd, colcnd, amax, &_equed);
}

/* zlaqhp */
/* Forward declaration */
extern void zlaqhp(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *s, double _Complex *scond, double _Complex *amax, char *equed);
FBR_EXPORT void cblas_zlaqhp(char uplo, int n, double _Complex *a, int lda, double _Complex *s, double _Complex *scond, double _Complex *amax, char equed) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    char _equed = equed;
    zlaqhp(&_uplo, &_n, a, &_lda, s, scond, amax, &_equed);
}

/* zlaqp2 */
/* Forward declaration */
extern void zlaqp2(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *s, double _Complex *scond, double _Complex *amax, char *equed);
FBR_EXPORT void cblas_zlaqp2(char uplo, int n, double _Complex *a, int lda, double _Complex *s, double _Complex *scond, double _Complex *amax, char equed) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    char _equed = equed;
    zlaqp2(&_uplo, &_n, a, &_lda, s, scond, amax, &_equed);
}

/* zlaqps */
/* Forward declaration */
extern void zlaqps(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *s, double _Complex *scond, double _Complex *amax, char *equed);
FBR_EXPORT void cblas_zlaqps(char uplo, int n, double _Complex *a, int lda, double _Complex *s, double _Complex *scond, double _Complex *amax, char equed) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    char _equed = equed;
    zlaqps(&_uplo, &_n, a, &_lda, s, scond, amax, &_equed);
}

/* zlaqsb */
/* Forward declaration */
extern void zlaqsb(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *s, double _Complex *scond, double _Complex *amax, char *equed);
FBR_EXPORT void cblas_zlaqsb(char uplo, int n, double _Complex *a, int lda, double _Complex *s, double _Complex *scond, double _Complex *amax, char equed) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    char _equed = equed;
    zlaqsb(&_uplo, &_n, a, &_lda, s, scond, amax, &_equed);
}

/* zlaqsp */
/* Forward declaration */
extern void zlaqsp(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *s, double _Complex *scond, double _Complex *amax, char *equed);
FBR_EXPORT void cblas_zlaqsp(char uplo, int n, double _Complex *a, int lda, double _Complex *s, double _Complex *scond, double _Complex *amax, char equed) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    char _equed = equed;
    zlaqsp(&_uplo, &_n, a, &_lda, s, scond, amax, &_equed);
}

/* zlaqsy */
/* Forward declaration */
extern void zlaqsy(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *s, double _Complex *scond, double _Complex *amax, char *equed);
FBR_EXPORT void cblas_zlaqsy(char uplo, int n, double _Complex *a, int lda, double _Complex *s, double _Complex *scond, double _Complex *amax, char equed) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    char _equed = equed;
    zlaqsy(&_uplo, &_n, a, &_lda, s, scond, amax, &_equed);
}

/* zlarfb */
/* Forward declaration */
extern void zlarfb(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, double _Complex *v, int *ldv, double _Complex *t, int *ldt, double _Complex *c, int *ldc, double _Complex *work, int *ldwork);
FBR_EXPORT void cblas_zlarfb(char side, char trans, char direct, char storev, int m, int n, int k, double _Complex *v, int *ldv, double _Complex *t, int ldt, double _Complex *c, int ldc, double _Complex *work, int ldwork) {
    char _side = side;
    char _trans = trans;
    char _direct = direct;
    char _storev = storev;
    int _m = m;
    int _n = n;
    int _k = k;
    int _ldt = ldt;
    int _ldc = ldc;
    int _ldwork = ldwork;
    zlarfb(&_side, &_trans, &_direct, &_storev, &_m, &_n, &_k, v, ldv, t, &_ldt, c, &_ldc, work, &_ldwork);
}

/* zlarfx */
/* Forward declaration */
extern void zlarfx(char *side, char *trans, int *m, int *n, int *k, double _Complex *v, int *incv, double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work);
FBR_EXPORT void cblas_zlarfx(char side, char trans, int m, int n, int k, double _Complex *v, int *incv, double _Complex *tau, double _Complex *c, int ldc, double _Complex *work) {
    char _side = side;
    char _trans = trans;
    int _m = m;
    int _n = n;
    int _k = k;
    int _ldc = ldc;
    zlarfx(&_side, &_trans, &_m, &_n, &_k, v, incv, tau, c, &_ldc, work);
}

/* zlargv */
/* Forward declaration */
extern void zlargv(int *n, double _Complex *x, int *incx, double _Complex *y, int *incy, double *c, double _Complex *s, int *incc);
FBR_EXPORT void cblas_zlargv(int n, double _Complex *x, int incx, double _Complex *y, int incy, double *c, double _Complex *s, int *incc) {
    int _n = n;
    int _incx = incx;
    int _incy = incy;
    zlargv(&_n, x, &_incx, y, &_incy, c, s, incc);
}

/* zlartv */
/* Forward declaration */
extern void zlartv(int *n, double _Complex *x, int *incx, double _Complex *y, int *incy, double *c, double _Complex *s, int *incc);
FBR_EXPORT void cblas_zlartv(int n, double _Complex *x, int incx, double _Complex *y, int incy, double *c, double _Complex *s, int *incc) {
    int _n = n;
    int _incx = incx;
    int _incy = incy;
    zlartv(&_n, x, &_incx, y, &_incy, c, s, incc);
}

/* zlarz */
/* Forward declaration */
extern void zlarz(char *side, char *trans, int *m, int *n, int *l, double _Complex *a, int *lda, double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork);
FBR_EXPORT void cblas_zlarz(char side, char trans, int m, int n, int l, double _Complex *a, int lda, double _Complex *tau, double _Complex *c, int ldc, double _Complex *work, int lwork) {
    char _side = side;
    char _trans = trans;
    int _m = m;
    int _n = n;
    int _l = l;
    int _lda = lda;
    int _ldc = ldc;
    int _lwork = lwork;
    zlarz(&_side, &_trans, &_m, &_n, &_l, a, &_lda, tau, c, &_ldc, work, &_lwork);
}

/* zlarzb */
/* Forward declaration */
extern void zlarzb(char *side, char *trans, int *m, int *n, int *l, double _Complex *a, int *lda, double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork);
FBR_EXPORT void cblas_zlarzb(char side, char trans, int m, int n, int l, double _Complex *a, int lda, double _Complex *tau, double _Complex *c, int ldc, double _Complex *work, int lwork) {
    char _side = side;
    char _trans = trans;
    int _m = m;
    int _n = n;
    int _l = l;
    int _lda = lda;
    int _ldc = ldc;
    int _lwork = lwork;
    zlarzb(&_side, &_trans, &_m, &_n, &_l, a, &_lda, tau, c, &_ldc, work, &_lwork);
}

/* zlarzt */
/* Forward declaration */
extern void zlarzt(char *side, char *trans, int *m, int *n, int *l, double _Complex *a, int *lda, double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork);
FBR_EXPORT void cblas_zlarzt(char side, char trans, int m, int n, int l, double _Complex *a, int lda, double _Complex *tau, double _Complex *c, int ldc, double _Complex *work, int lwork) {
    char _side = side;
    char _trans = trans;
    int _m = m;
    int _n = n;
    int _l = l;
    int _lda = lda;
    int _ldc = ldc;
    int _lwork = lwork;
    zlarzt(&_side, &_trans, &_m, &_n, &_l, a, &_lda, tau, c, &_ldc, work, &_lwork);
}

/* zlassq */
/* Forward declaration */
extern void zlassq(int *n, double _Complex *x, int *incx, double *scale, double *sumsq);
FBR_EXPORT void cblas_zlassq(int n, double _Complex *x, int incx, double *scale, double *sumsq) {
    int _n = n;
    int _incx = incx;
    zlassq(&_n, x, &_incx, scale, sumsq);
}

/* zlatbs */
/* Forward declaration */
extern void zlatbs(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, double _Complex *ab, int *ldab, double _Complex *x, double _Complex *scale, double _Complex *cnorm, int *info);
FBR_EXPORT void cblas_zlatbs(char uplo, char trans, char diag, char *normin, int n, int kd, double _Complex *ab, int ldab, double _Complex *x, double _Complex *scale, double _Complex *cnorm, int *info) {
    char _uplo = uplo;
    char _trans = trans;
    char _diag = diag;
    int _n = n;
    int _kd = kd;
    int _ldab = ldab;
    zlatbs(&_uplo, &_trans, &_diag, normin, &_n, &_kd, ab, &_ldab, x, scale, cnorm, info);
}

/* zlatdf */
/* Forward declaration */
extern void zlatdf(int *ijob, int *n, double _Complex *z, int *ldz, double _Complex *rhs, double _Complex *rdsum, double _Complex *rdscal, int *ipiv, int *jpiv);
FBR_EXPORT void cblas_zlatdf(int *ijob, int n, double _Complex *z, int ldz, double _Complex *rhs, double _Complex *rdsum, double _Complex *rdscal, int *ipiv, int *jpiv) {
    int _n = n;
    int _ldz = ldz;
    zlatdf(ijob, &_n, z, &_ldz, rhs, rdsum, rdscal, ipiv, jpiv);
}

/* zlatps */
/* Forward declaration */
extern void zlatps(char *uplo, char *trans, char *diag, char *normin, int *n, double _Complex *ap, double _Complex *x, double _Complex *scale, double _Complex *cnorm, int *info);
FBR_EXPORT void cblas_zlatps(char uplo, char trans, char diag, char *normin, int n, double _Complex *ap, double _Complex *x, double _Complex *scale, double _Complex *cnorm, int *info) {
    char _uplo = uplo;
    char _trans = trans;
    char _diag = diag;
    int _n = n;
    zlatps(&_uplo, &_trans, &_diag, normin, &_n, ap, x, scale, cnorm, info);
}

/* zlatrd */
/* Forward declaration */
extern void zlatrd(char *uplo, int *n, int *nb, double _Complex *a, int *lda, double _Complex *e, double _Complex *tau, double _Complex *w, int *ldw);
FBR_EXPORT void cblas_zlatrd(char uplo, int n, int nb, double _Complex *a, int lda, double _Complex *e, double _Complex *tau, double _Complex *w, int *ldw) {
    char _uplo = uplo;
    int _n = n;
    int _nb = nb;
    int _lda = lda;
    zlatrd(&_uplo, &_n, &_nb, a, &_lda, e, tau, w, ldw);
}

/* zlatrs */
/* Forward declaration */
extern void zlatrs(char *uplo, char *trans, char *diag, char *normin, int *n, double _Complex *a, int *lda, double _Complex *x, double _Complex *scale, double _Complex *cnorm, int *info);
FBR_EXPORT void cblas_zlatrs(char uplo, char trans, char diag, char *normin, int n, double _Complex *a, int lda, double _Complex *x, double _Complex *scale, double _Complex *cnorm, int *info) {
    char _uplo = uplo;
    char _trans = trans;
    char _diag = diag;
    int _n = n;
    int _lda = lda;
    zlatrs(&_uplo, &_trans, &_diag, normin, &_n, a, &_lda, x, scale, cnorm, info);
}

/* zlatrz */
/* Forward declaration */
extern void zlatrz(int *m, int *n, int *l, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work);
FBR_EXPORT void cblas_zlatrz(int m, int n, int l, double _Complex *a, int lda, double _Complex *tau, double _Complex *work) {
    int _m = m;
    int _n = n;
    int _l = l;
    int _lda = lda;
    zlatrz(&_m, &_n, &_l, a, &_lda, tau, work);
}

/* zlauu2 */
/* Forward declaration */
extern void zlauu2(char *uplo, int *n, double _Complex *a, int *lda, int *info);
FBR_EXPORT void cblas_zlauu2(char uplo, int n, double _Complex *a, int lda, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    zlauu2(&_uplo, &_n, a, &_lda, info);
}

/* zlauum */
/* Forward declaration */
extern void zlauum(char *uplo, int *n, double _Complex *a, int *lda, int *info);
FBR_EXPORT void cblas_zlauum(char uplo, int n, double _Complex *a, int lda, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    zlauum(&_uplo, &_n, a, &_lda, info);
}

/* ztgex2 */
/* Forward declaration */
extern void ztgex2(int *wantq, int *wantz, int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb, double _Complex *q, int *ldq, double _Complex *z, int *ldz, int *j1, int *info);
FBR_EXPORT void cblas_ztgex2(int wantq, int wantz, int n, double _Complex *a, int lda, double _Complex *b, int ldb, double _Complex *q, int ldq, double _Complex *z, int ldz, int j1, int *info) {
    int _wantq = wantq;
    int _wantz = wantz;
    int _n = n;
    int _lda = lda;
    int _ldb = ldb;
    int _ldq = ldq;
    int _ldz = ldz;
    int _j1 = j1;
    ztgex2(&_wantq, &_wantz, &_n, a, &_lda, b, &_ldb, q, &_ldq, z, &_ldz, &_j1, info);
}

/* ===== Phase 5 Batch 2: Missing auxiliary wrappers ===== */

/* zlacon */
/* Forward declaration */
extern void zlacon_(int *n, double *v, double *x, double *est, int *kase);
FBR_EXPORT void cblas_zlacon(int n, double *v, double *x, double *est, int *kase) {
    int _n = n;
    zlacon_(&_n, v, x, est, kase);
}

/* clanhs */
/* Forward declaration */
extern float clanhs_(char *norm, int *n, float _Complex *a, int *lda, float *work);
FBR_EXPORT float cblas_clanhs(char norm, int n, float _Complex *a, int lda, float *work) {
    int _n = n;
    int _lda = lda;
    return clanhs_(&norm, &_n, a, &_lda, work);
}

/* clasr */
/* Forward declaration */
extern void clasr_(char *side, char *pivot, char *direct, int *m, int *n,
                   float *c, float *s, float _Complex *a, int *lda);
FBR_EXPORT void cblas_clasr(char side, char pivot, char direct, int m, int n,
                             float *c, float *s, float _Complex *a, int lda) {
    int _m = m;
    int _n = n;
    int _lda = lda;
    clasr_(&side, &pivot, &direct, &_m, &_n, c, s, a, &_lda);
}

/* zlasr */
/* Forward declaration */
extern void zlasr_(char *side, char *pivot, char *direct, int *m, int *n,
                   double *c, double *s, double _Complex *a, int *lda);
FBR_EXPORT void cblas_zlasr(char side, char pivot, char direct, int m, int n,
                             double *c, double *s, double _Complex *a, int lda) {
    int _m = m;
    int _n = n;
    int _lda = lda;
    zlasr_(&side, &pivot, &direct, &_m, &_n, c, s, a, &_lda);
}

/* clar2v */
/* Forward declaration */
extern void clar2v_(int *n, float _Complex *x, float _Complex *y, float _Complex *z,
                    int *incx, float *c, float _Complex *s, int *incc);
FBR_EXPORT void cblas_clar2v(int n, float _Complex *x, float _Complex *y, float _Complex *z,
                              int incx, float *c, float _Complex *s, int *incc) {
    int _n = n;
    int _incx = incx;
    clar2v_(&_n, x, y, z, &_incx, c, s, incc);
}

/* zlar2v */
/* Forward declaration */
extern void zlar2v_(int *n, double _Complex *x, double _Complex *y, double _Complex *z,
                    int *incx, double *c, double _Complex *s, int *incc);
FBR_EXPORT void cblas_zlar2v(int n, double _Complex *x, double _Complex *y, double _Complex *z,
                              int incx, double *c, double _Complex *s, int *incc) {
    int _n = n;
    int _incx = incx;
    zlar2v_(&_n, x, y, z, &_incx, c, s, incc);
}
