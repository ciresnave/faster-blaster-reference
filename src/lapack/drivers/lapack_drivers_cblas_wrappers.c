/**
 * @file lapack_drivers_cblas_wrappers.c
 * @brief cblas_* wrappers for faster-blaster-reference DLL — drivers operations.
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

/* === Forward declarations === */
int cggsvd_ref(char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, float _Complex *a, int lda, float _Complex *b, int ldb, float *alpha, float *beta, float _Complex *u, int ldu, float _Complex *v, int ldv, float _Complex *q, int ldq, float _Complex *work, int lwork, float *rwork, int *iwork, int *info); /* CGGSVD - Complex single-precision generalized singular value decomposition (STUB) */ int cggsvd_ref(char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, float _Complex *a, int lda, float _Complex *b, int ldb, float *alpha, float *beta, float _Complex *u, int ldu, float _Complex *v, int ldv, float _Complex *q, int ldq, float _Complex *work, int lwork, float *rwork, int *iwork, int *info);
int clacn2_ref(int n, float _Complex *v, float _Complex *x, int *isgn, float *est, int *kase, int *iseed);
void clacpy_ref(char uplo, int m, int n, const float _Complex *a, int lda, float _Complex *b, int ldb);
float clantr_ref(char norm, char uplo, char diag, int m, int n, const float _Complex *a, int lda, float *work);
int claqge_ref(int m, int n, float _Complex *a, int lda, float *r, float *c, float rowcnd, float colcnd, float amax);
int claqhe_ref(char uplo, int n, float _Complex *a, int lda, float *s, float scond, float amax);
void clartg_ref(float _Complex f, float _Complex g, float *cs, float _Complex *sn, float _Complex *r);
int clascl_ref(char type, int kl, int ku, float cfrom, float cto, int m, int n, float _Complex *a, int lda);
void clatg1_ref(float _Complex f, float _Complex g, float *cs, float _Complex *sn);
int dggsvd_ref(char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, double *a, int lda, double *b, int ldb, double *alpha, double *beta, double *u, int ldu, double *v, int ldv, double *q, int ldq, double *work, int lwork, int *iwork, int *info); /* DGGSVD - Double-precision generalized singular value decomposition (STUB) */ int dggsvd_ref(char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, double *a, int lda, double *b, int ldb, double *alpha, double *beta, double *u, int ldu, double *v, int ldv, double *q, int ldq, double *work, int lwork, int *iwork, int *info);
int dlacn2_ref(int n, double *v, double *x, int *isgn, double *est, int *kase, int *iseed);
void dlacpy_ref(char uplo, int m, int n, const double *a, int lda, double *b, int ldb);
double dlamch_ref(char cmach);
int dlanhe_ref(char norm, char uplo, int n, const double *a, int lda, double *work); int dlansy_ref(char norm, char uplo, int n, const double *a, int lda, double *work); int dpotrf_ref(char uplo, int n, double *a, int lda, int *info); int dtrsm_ref(char side, char uplo, char transa, char diag, int m, int n, double alpha, const double *a, int lda, double *b, int ldb); int dsytrd_ref(char uplo, int n, double *a, int lda, double *d, double *e, double *tau, double *work, int lwork, int *info); int dstebz_ref(char range, char order, int n, double vl, double vu, int il, int iu, double abstol, const double *d, const double *e, int *m, int *nsplit, double *w, int *iblock, int *isplit, double *work, int *iwork, int *info); int dstein_ref(int n, const double *d, const double *e, int m, const double *w, const int *iblock, const int *isplit, double *z, int ldz, double *work, int *iwork, int *ifail, int *info); int dormtr_ref(char side, char uplo, char trans, int m, int n, double *a, int lda, const double *tau, double *c, int ldc, double *work, int lwork, int *info); /* DSYGVX - Generalized symmetric eigenvalue solver with range selection (double) */ int dsygvx_ref(int itype, char jobz, char range, char uplo, int n, double *a, int lda, double *b, int ldb, double vl, double vu, int il, int iu, double abstol, int *m, double *w, double *z, int ldz, double *work, int lwork, int *iwork, int *ifail, int *info);
double dlantr_ref(char norm, char uplo, char diag, int m, int n, const double *a, int lda, double *work);
int dlaqge_ref(int m, int n, double *a, int lda, double *r, double *c, double rowcnd, double colcnd, double amax);
int dlaqsy_ref(char uplo, int n, double *a, int lda, double *s, double scond, double amax);
void dlartg_ref(double f, double g, double *cs, double *sn, double *r);
int dlascl_ref(char type, int kl, int ku, double cfrom, double cto, int m, int n, double *a, int lda);
void dlasrt_ref(char id, int n, double *d);
void dlatg1_ref(double f, double g, double *cs, double *sn);
int ilaenv_ref(int ispec, const char *name, const char *opts, int n1, int n2, int n3, int n4);
int lsame_ref(char ca, char cb);
int sggsvd_ref(char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, float *a, int lda, float *b, int ldb, float *alpha, float *beta, float *u, int ldu, float *v, int ldv, float *q, int ldq, float *work, int lwork, int *iwork, int *info); /* SGGSVD - Single-precision generalized singular value decomposition (STUB) */ int sggsvd_ref(char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, float *a, int lda, float *b, int ldb, float *alpha, float *beta, float *u, int ldu, float *v, int ldv, float *q, int ldq, float *work, int lwork, int *iwork, int *info);
int slacn2_ref(int n, float *v, float *x, int *isgn, float *est, int *kase, int *iseed);
void slacpy_ref(char uplo, int m, int n, const float *a, int lda, float *b, int ldb);
float slamch_ref(char cmach);
int slanhe_ref(char norm, char uplo, int n, const float *a, int lda, float *work); int slansy_ref(char norm, char uplo, int n, const float *a, int lda, float *work); int spotrf_ref(char uplo, int n, float *a, int lda, int *info); int strsm_ref(char side, char uplo, char transa, char diag, int m, int n, float alpha, const float *a, int lda, float *b, int ldb); int ssytrd_ref(char uplo, int n, float *a, int lda, float *d, float *e, float *tau, float *work, int lwork, int *info); int sstebz_ref(char range, char order, int n, float vl, float vu, int il, int iu, float abstol, const float *d, const float *e, int *m, int *nsplit, float *w, int *iblock, int *isplit, float *work, int *iwork, int *info); int sstein_ref(int n, const float *d, const float *e, int m, const float *w, const int *iblock, const int *isplit, float *z, int ldz, float *work, int *iwork, int *ifail, int *info); int sormtr_ref(char side, char uplo, char trans, int m, int n, float *a, int lda, const float *tau, float *c, int ldc, float *work, int lwork, int *info); /* SSYGVX - Generalized symmetric eigenvalue solver with range selection (single) */ int ssygvx_ref(int itype, char jobz, char range, char uplo, int n, float *a, int lda, float *b, int ldb, float vl, float vu, int il, int iu, float abstol, int *m, float *w, float *z, int ldz, float *work, int lwork, int *iwork, int *ifail, int *info);
float slantr_ref(char norm, char uplo, char diag, int m, int n, const float *a, int lda, float *work);
int slaqge_ref(int m, int n, float *a, int lda, float *r, float *c, float rowcnd, float colcnd, float amax);
int slaqsy_ref(char uplo, int n, float *a, int lda, float *s, float scond, float amax);
void slartg_ref(float f, float g, float *cs, float *sn, float *r);
int slascl_ref(char type, int kl, int ku, float cfrom, float cto, int m, int n, float *a, int lda);
void slasrt_ref(char id, int n, float *d);
void slatg1_ref(float f, float g, float *cs, float *sn);
int zggsvd_ref(char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, double _Complex *a, int lda, double _Complex *b, int ldb, double *alpha, double *beta, double _Complex *u, int ldu, double _Complex *v, int ldv, double _Complex *q, int ldq, double _Complex *work, int lwork, double *rwork, int *iwork, int *info); /* ZGGSVD - Complex double-precision generalized singular value decomposition (STUB) */ int zggsvd_ref(char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, double _Complex *a, int lda, double _Complex *b, int ldb, double *alpha, double *beta, double _Complex *u, int ldu, double _Complex *v, int ldv, double _Complex *q, int ldq, double _Complex *work, int lwork, double *rwork, int *iwork, int *info);
int zlacn2_ref(int n, double _Complex *v, double _Complex *x, int *isgn, double *est, int *kase, int *iseed);
void zlacpy_ref(char uplo, int m, int n, const double _Complex *a, int lda, double _Complex *b, int ldb);
double zlantr_ref(char norm, char uplo, char diag, int m, int n, const double _Complex *a, int lda, double *work);
int zlaqge_ref(int m, int n, double _Complex *a, int lda, double *r, double *c, double rowcnd, double colcnd, double amax);
int zlaqhe_ref(char uplo, int n, double _Complex *a, int lda, double *s, double scond, double amax);
void zlartg_ref(double _Complex f, double _Complex g, double *cs, double _Complex *sn, double _Complex *r);
int zlascl_ref(char type, int kl, int ku, double cfrom, double cto, int m, int n, double _Complex *a, int lda);
void zlatg1_ref(double _Complex f, double _Complex g, double *cs, double _Complex *sn);

/* === Wrappers === */

FBR_EXPORT int cblas_cggsvd(int layout, char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, float_complex *a, int lda, float_complex *b, int ldb, float *alpha, float *beta, float_complex *u, int ldu, float_complex *v, int ldv, float_complex *q, int ldq, float_complex *work, int lwork, float *rwork, int *iwork, int *info); /* CGGSVD - Complex single-precision generalized singular value decomposition (STUB) */ int cggsvd_ref(char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, float_complex *a, int lda, float_complex *b, int ldb, float *alpha, float *beta, float_complex *u, int ldu, float_complex *v, int ldv, float_complex *q, int ldq, float_complex *work, int lwork, float *rwork, int *iwork, int *info) {
    (void)layout;
    return cggsvd_ref(jobu, jobv, jobq, m, n, p, k, l, a, lda, b, ldb, alpha, beta, u, ldu, v, ldv, q, ldq, work, lwork, rwork, iwork, jobu, jobv, jobq, m, n, p, k, l, a, lda, b, ldb, alpha, beta, u, ldu, v, ldv, q, ldq, work, lwork, rwork, iwork, info);
}

FBR_EXPORT int cblas_clacn2(int layout, int n, float_complex *v, float_complex *x, int *isgn, float *est, int *kase, int *iseed) {
    (void)layout;
    return clacn2_ref(n, v, x, isgn, est, kase, iseed);
}

FBR_EXPORT void cblas_clacpy(int layout, int uplo, int m, int n, const float_complex *a, int lda, float_complex *b, int ldb) {
    (void)layout;
    clacpy_ref(fb_uplo_c(uplo), m, n, a, lda, b, ldb);
}

FBR_EXPORT float cblas_clantr(int layout, char norm, int uplo, int diag, int m, int n, const float_complex *a, int lda, float *work) {
    (void)layout;
    return clantr_ref(norm, fb_uplo_c(uplo), fb_diag_c(diag), m, n, a, lda, work);
}

FBR_EXPORT int cblas_claqge(int layout, int m, int n, float_complex *a, int lda, float *r, float *c, float rowcnd, float colcnd, float amax) {
    (void)layout;
    return claqge_ref(m, n, a, lda, r, c, rowcnd, colcnd, amax);
}

FBR_EXPORT int cblas_claqhe(int layout, int uplo, int n, float_complex *a, int lda, float *s, float scond, float amax) {
    (void)layout;
    return claqhe_ref(fb_uplo_c(uplo), n, a, lda, s, scond, amax);
}

FBR_EXPORT void cblas_clartg(int layout, float_complex f, float_complex g, float *cs, float_complex *sn, float_complex *r) {
    (void)layout;
    clartg_ref(f, g, cs, sn, r);
}

FBR_EXPORT int cblas_clascl(int layout, char type, int kl, int ku, float cfrom, float cto, int m, int n, float_complex *a, int lda) {
    (void)layout;
    return clascl_ref(type, kl, ku, cfrom, cto, m, n, a, lda);
}

FBR_EXPORT void cblas_clatg1(int layout, float_complex f, float_complex g, float *cs, float_complex *sn) {
    (void)layout;
    clatg1_ref(f, g, cs, sn);
}

FBR_EXPORT int cblas_dggsvd(int layout, char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, double *a, int lda, double *b, int ldb, double *alpha, double *beta, double *u, int ldu, double *v, int ldv, double *q, int ldq, double *work, int lwork, int *iwork, int *info); /* DGGSVD - Double-precision generalized singular value decomposition (STUB) */ int dggsvd_ref(char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, double *a, int lda, double *b, int ldb, double *alpha, double *beta, double *u, int ldu, double *v, int ldv, double *q, int ldq, double *work, int lwork, int *iwork, int *info) {
    (void)layout;
    return dggsvd_ref(jobu, jobv, jobq, m, n, p, k, l, a, lda, b, ldb, alpha, beta, u, ldu, v, ldv, q, ldq, work, lwork, iwork, jobu, jobv, jobq, m, n, p, k, l, a, lda, b, ldb, alpha, beta, u, ldu, v, ldv, q, ldq, work, lwork, iwork, info);
}

FBR_EXPORT int cblas_dlacn2(int layout, int n, double *v, double *x, int *isgn, double *est, int *kase, int *iseed) {
    (void)layout;
    return dlacn2_ref(n, v, x, isgn, est, kase, iseed);
}

FBR_EXPORT void cblas_dlacpy(int layout, int uplo, int m, int n, const double *a, int lda, double *b, int ldb) {
    (void)layout;
    dlacpy_ref(fb_uplo_c(uplo), m, n, a, lda, b, ldb);
}

FBR_EXPORT double cblas_dlamch(int layout, char cmach) {
    (void)layout;
    return dlamch_ref(cmach);
}

FBR_EXPORT int cblas_dlanhe(int layout, char norm, int uplo, int n, const double *a, int lda, double *work); int dlansy_ref(char norm, int uplo, int n, const double *a, int lda, double *work); int dpotrf_ref(int uplo, int n, double *a, int lda, int *info); int dtrsm_ref(int side, int uplo, int transa, int diag, int m, int n, double alpha, const double *a, int lda, double *b, int ldb); int dsytrd_ref(int uplo, int n, double *a, int lda, double *d, double *e, double *tau, double *work, int lwork, int *info); int dstebz_ref(char range, char order, int n, double vl, double vu, int il, int iu, double abstol, const double *d, const double *e, int *m, int *nsplit, double *w, int *iblock, int *isplit, double *work, int *iwork, int *info); int dstein_ref(int n, const double *d, const double *e, int m, const double *w, const int *iblock, const int *isplit, double *z, int ldz, double *work, int *iwork, int *ifail, int *info); int dormtr_ref(int side, int uplo, int trans, int m, int n, double *a, int lda, const double *tau, double *c, int ldc, double *work, int lwork, int *info); /* DSYGVX - Generalized symmetric eigenvalue solver with range selection (double) */ int dsygvx_ref(int itype, char jobz, char range, int uplo, int n, double *a, int lda, double *b, int ldb, double vl, double vu, int il, int iu, double abstol, int *m, double *w, double *z, int ldz, double *work, int lwork, int *iwork, int *ifail, int *info) {
    (void)layout;
    return dlanhe_ref(norm, fb_uplo_c(uplo), n, a, lda, norm, fb_uplo_c(uplo), n, a, lda, fb_uplo_c(uplo), n, a, lda, fb_side_c(side), fb_uplo_c(uplo), fb_trans_c(transa), fb_diag_c(diag), m, n, alpha, a, lda, b, fb_uplo_c(uplo), n, a, lda, d, e, tau, work, lwork, range, order, n, vl, vu, il, iu, abstol, d, e, m, nsplit, w, iblock, isplit, work, iwork, n, d, e, m, w, iblock, isplit, z, ldz, work, iwork, ifail, fb_side_c(side), fb_uplo_c(uplo), fb_trans_c(trans), m, n, a, lda, tau, c, ldc, work, lwork, itype, jobz, range, fb_uplo_c(uplo), n, a, lda, b, ldb, vl, vu, il, iu, abstol, m, w, z, ldz, work, lwork, iwork, ifail, info);
}

FBR_EXPORT double cblas_dlantr(int layout, char norm, int uplo, int diag, int m, int n, const double *a, int lda, double *work) {
    (void)layout;
    return dlantr_ref(norm, fb_uplo_c(uplo), fb_diag_c(diag), m, n, a, lda, work);
}

FBR_EXPORT int cblas_dlaqge(int layout, int m, int n, double *a, int lda, double *r, double *c, double rowcnd, double colcnd, double amax) {
    (void)layout;
    return dlaqge_ref(m, n, a, lda, r, c, rowcnd, colcnd, amax);
}

FBR_EXPORT int cblas_dlaqsy(int layout, int uplo, int n, double *a, int lda, double *s, double scond, double amax) {
    (void)layout;
    return dlaqsy_ref(fb_uplo_c(uplo), n, a, lda, s, scond, amax);
}

FBR_EXPORT void cblas_dlartg(int layout, double f, double g, double *cs, double *sn, double *r) {
    (void)layout;
    dlartg_ref(f, g, cs, sn, r);
}

FBR_EXPORT int cblas_dlascl(int layout, char type, int kl, int ku, double cfrom, double cto, int m, int n, double *a, int lda) {
    (void)layout;
    return dlascl_ref(type, kl, ku, cfrom, cto, m, n, a, lda);
}

FBR_EXPORT void cblas_dlasrt(int layout, char id, int n, double *d) {
    (void)layout;
    dlasrt_ref(id, n, d);
}

FBR_EXPORT void cblas_dlatg1(int layout, double f, double g, double *cs, double *sn) {
    (void)layout;
    dlatg1_ref(f, g, cs, sn);
}

FBR_EXPORT int cblas_ilaenv(int layout, int ispec, charname, charopts, int n1, int n2, int n3, int n4) {
    (void)layout;
    return ilaenv_ref(ispec, &name, &opts, n1, n2, n3, n4);
}

FBR_EXPORT int cblas_lsame(int layout, char ca, char cb) {
    (void)layout;
    return lsame_ref(ca, cb);
}

FBR_EXPORT int cblas_sggsvd(int layout, char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, float *a, int lda, float *b, int ldb, float *alpha, float *beta, float *u, int ldu, float *v, int ldv, float *q, int ldq, float *work, int lwork, int *iwork, int *info); /* SGGSVD - Single-precision generalized singular value decomposition (STUB) */ int sggsvd_ref(char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, float *a, int lda, float *b, int ldb, float *alpha, float *beta, float *u, int ldu, float *v, int ldv, float *q, int ldq, float *work, int lwork, int *iwork, int *info) {
    (void)layout;
    return sggsvd_ref(jobu, jobv, jobq, m, n, p, k, l, a, lda, b, ldb, alpha, beta, u, ldu, v, ldv, q, ldq, work, lwork, iwork, jobu, jobv, jobq, m, n, p, k, l, a, lda, b, ldb, alpha, beta, u, ldu, v, ldv, q, ldq, work, lwork, iwork, info);
}

FBR_EXPORT int cblas_slacn2(int layout, int n, float *v, float *x, int *isgn, float *est, int *kase, int *iseed) {
    (void)layout;
    return slacn2_ref(n, v, x, isgn, est, kase, iseed);
}

FBR_EXPORT void cblas_slacpy(int layout, int uplo, int m, int n, const float *a, int lda, float *b, int ldb) {
    (void)layout;
    slacpy_ref(fb_uplo_c(uplo), m, n, a, lda, b, ldb);
}

FBR_EXPORT float cblas_slamch(int layout, char cmach) {
    (void)layout;
    return slamch_ref(cmach);
}

FBR_EXPORT int cblas_slanhe(int layout, char norm, int uplo, int n, const float *a, int lda, float *work); int slansy_ref(char norm, int uplo, int n, const float *a, int lda, float *work); int spotrf_ref(int uplo, int n, float *a, int lda, int *info); int strsm_ref(int side, int uplo, int transa, int diag, int m, int n, float alpha, const float *a, int lda, float *b, int ldb); int ssytrd_ref(int uplo, int n, float *a, int lda, float *d, float *e, float *tau, float *work, int lwork, int *info); int sstebz_ref(char range, char order, int n, float vl, float vu, int il, int iu, float abstol, const float *d, const float *e, int *m, int *nsplit, float *w, int *iblock, int *isplit, float *work, int *iwork, int *info); int sstein_ref(int n, const float *d, const float *e, int m, const float *w, const int *iblock, const int *isplit, float *z, int ldz, float *work, int *iwork, int *ifail, int *info); int sormtr_ref(int side, int uplo, int trans, int m, int n, float *a, int lda, const float *tau, float *c, int ldc, float *work, int lwork, int *info); /* SSYGVX - Generalized symmetric eigenvalue solver with range selection (single) */ int ssygvx_ref(int itype, char jobz, char range, int uplo, int n, float *a, int lda, float *b, int ldb, float vl, float vu, int il, int iu, float abstol, int *m, float *w, float *z, int ldz, float *work, int lwork, int *iwork, int *ifail, int *info) {
    (void)layout;
    return slanhe_ref(norm, fb_uplo_c(uplo), n, a, lda, norm, fb_uplo_c(uplo), n, a, lda, fb_uplo_c(uplo), n, a, lda, fb_side_c(side), fb_uplo_c(uplo), fb_trans_c(transa), fb_diag_c(diag), m, n, alpha, a, lda, b, fb_uplo_c(uplo), n, a, lda, d, e, tau, work, lwork, range, order, n, vl, vu, il, iu, abstol, d, e, m, nsplit, w, iblock, isplit, work, iwork, n, d, e, m, w, iblock, isplit, z, ldz, work, iwork, ifail, fb_side_c(side), fb_uplo_c(uplo), fb_trans_c(trans), m, n, a, lda, tau, c, ldc, work, lwork, itype, jobz, range, fb_uplo_c(uplo), n, a, lda, b, ldb, vl, vu, il, iu, abstol, m, w, z, ldz, work, lwork, iwork, ifail, info);
}

FBR_EXPORT float cblas_slantr(int layout, char norm, int uplo, int diag, int m, int n, const float *a, int lda, float *work) {
    (void)layout;
    return slantr_ref(norm, fb_uplo_c(uplo), fb_diag_c(diag), m, n, a, lda, work);
}

FBR_EXPORT int cblas_slaqge(int layout, int m, int n, float *a, int lda, float *r, float *c, float rowcnd, float colcnd, float amax) {
    (void)layout;
    return slaqge_ref(m, n, a, lda, r, c, rowcnd, colcnd, amax);
}

FBR_EXPORT int cblas_slaqsy(int layout, int uplo, int n, float *a, int lda, float *s, float scond, float amax) {
    (void)layout;
    return slaqsy_ref(fb_uplo_c(uplo), n, a, lda, s, scond, amax);
}

FBR_EXPORT void cblas_slartg(int layout, float f, float g, float *cs, float *sn, float *r) {
    (void)layout;
    slartg_ref(f, g, cs, sn, r);
}

FBR_EXPORT int cblas_slascl(int layout, char type, int kl, int ku, float cfrom, float cto, int m, int n, float *a, int lda) {
    (void)layout;
    return slascl_ref(type, kl, ku, cfrom, cto, m, n, a, lda);
}

FBR_EXPORT void cblas_slasrt(int layout, char id, int n, float *d) {
    (void)layout;
    slasrt_ref(id, n, d);
}

FBR_EXPORT void cblas_slatg1(int layout, float f, float g, float *cs, float *sn) {
    (void)layout;
    slatg1_ref(f, g, cs, sn);
}

FBR_EXPORT int cblas_zggsvd(int layout, char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, double_complex *a, int lda, double_complex *b, int ldb, double *alpha, double *beta, double_complex *u, int ldu, double_complex *v, int ldv, double_complex *q, int ldq, double_complex *work, int lwork, double *rwork, int *iwork, int *info); /* ZGGSVD - Complex double-precision generalized singular value decomposition (STUB) */ int zggsvd_ref(char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, double_complex *a, int lda, double_complex *b, int ldb, double *alpha, double *beta, double_complex *u, int ldu, double_complex *v, int ldv, double_complex *q, int ldq, double_complex *work, int lwork, double *rwork, int *iwork, int *info) {
    (void)layout;
    return zggsvd_ref(jobu, jobv, jobq, m, n, p, k, l, a, lda, b, ldb, alpha, beta, u, ldu, v, ldv, q, ldq, work, lwork, rwork, iwork, jobu, jobv, jobq, m, n, p, k, l, a, lda, b, ldb, alpha, beta, u, ldu, v, ldv, q, ldq, work, lwork, rwork, iwork, info);
}

FBR_EXPORT int cblas_zlacn2(int layout, int n, double_complex *v, double_complex *x, int *isgn, double *est, int *kase, int *iseed) {
    (void)layout;
    return zlacn2_ref(n, v, x, isgn, est, kase, iseed);
}

FBR_EXPORT void cblas_zlacpy(int layout, int uplo, int m, int n, const double_complex *a, int lda, double_complex *b, int ldb) {
    (void)layout;
    zlacpy_ref(fb_uplo_c(uplo), m, n, a, lda, b, ldb);
}

FBR_EXPORT double cblas_zlantr(int layout, char norm, int uplo, int diag, int m, int n, const double_complex *a, int lda, double *work) {
    (void)layout;
    return zlantr_ref(norm, fb_uplo_c(uplo), fb_diag_c(diag), m, n, a, lda, work);
}

FBR_EXPORT int cblas_zlaqge(int layout, int m, int n, double_complex *a, int lda, double *r, double *c, double rowcnd, double colcnd, double amax) {
    (void)layout;
    return zlaqge_ref(m, n, a, lda, r, c, rowcnd, colcnd, amax);
}

FBR_EXPORT int cblas_zlaqhe(int layout, int uplo, int n, double_complex *a, int lda, double *s, double scond, double amax) {
    (void)layout;
    return zlaqhe_ref(fb_uplo_c(uplo), n, a, lda, s, scond, amax);
}

FBR_EXPORT void cblas_zlartg(int layout, double_complex f, double_complex g, double *cs, double_complex *sn, double_complex *r) {
    (void)layout;
    zlartg_ref(f, g, cs, sn, r);
}

FBR_EXPORT int cblas_zlascl(int layout, char type, int kl, int ku, double cfrom, double cto, int m, int n, double_complex *a, int lda) {
    (void)layout;
    return zlascl_ref(type, kl, ku, cfrom, cto, m, n, a, lda);
}

FBR_EXPORT void cblas_zlatg1(int layout, double_complex f, double_complex g, double *cs, double_complex *sn) {
    (void)layout;
    zlatg1_ref(f, g, cs, sn);
}
