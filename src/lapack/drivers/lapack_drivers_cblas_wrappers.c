/**
 * @file lapack_drivers_cblas_wrappers.c
 * @brief cblas_* wrappers for faster-blaster-reference DLL — drivers operations.
 *
 * Auto-generated: each wrapper adds int layout (ignored, col-major assumed),
 * converts CBLAS int enum params to char for the _ref implementation,
 * and casts complex pointer types appropriately.
 */

#include "complex_math_builtins.h"
#include <fbr_export.h>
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

/* Forward declarations for hesv and gtsv implementations */
int chetrf_ref(char uplo, int n, float _Complex *a, int lda, int *ipiv);
int chetrs_ref(const char *uplo, int n, int nrhs, const float _Complex *a, int lda, const int *ipiv, float _Complex *b,
               int ldb, int *info);
int zhetrf_ref(char uplo, int n, double _Complex *a, int lda, int *ipiv);
int zhetrs_ref(const char *uplo, int n, int nrhs, const double _Complex *a, int lda, const int *ipiv,
               double _Complex *b, int ldb, int *info);
int cgttrf_ref(int n, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *du2, int *ipiv,
               int *info);
int cgttrs_ref(char trans, int n, int nrhs, const float _Complex *dl, const float _Complex *d, const float _Complex *du,
               const float _Complex *du2, const int *ipiv, float _Complex *b, int ldb, int *info);
int zgttrf_ref(int n, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *du2, int *ipiv,
               int *info);
int zgttrs_ref(char trans, int n, int nrhs, const double _Complex *dl, const double _Complex *d,
               const double _Complex *du, const double _Complex *du2, const int *ipiv, double _Complex *b, int ldb,
               int *info);

/* Forward declarations for posv/ptsv/pbsv/ppsv implementations */
/* Note: spotrf_ref and dpotrf_ref are already declared above with an extra int *info param;  *       c/z potrf_ref are declared here with correct 4-param signature.                      *       Passing &(int){0} for the info arg on s/d variants is ABI-safe (arg is ignored).    */
int spotrs_ref(char uplo, int n, const float *a, int lda, float *b, int ldb, int nrhs);
int dpotrs_ref(char uplo, int n, const double *a, int lda, double *b, int ldb, int nrhs);
int cpotrf_ref(char uplo, int n, float _Complex *a, int lda);
int zpotrf_ref(char uplo, int n, double _Complex *a, int lda);
int cpotrs_ref(char uplo, int n, const float _Complex *a, int lda, float _Complex *b, int ldb, int nrhs);
int zpotrs_ref(char uplo, int n, const double _Complex *a, int lda, double _Complex *b, int ldb, int nrhs);
int spttrf_ref(int n, float *d, float *e, int *info);
int dpttrf_ref(int n, double *d, double *e, int *info);
int cpttrf_ref(int n, float *d, float _Complex *e, int *info);
int zpttrf_ref(int n, double *d, double _Complex *e, int *info);
int spttrs_ref(int n, int nrhs, const float *d, const float *e, float *b, int ldb, int *info);
int dpttrs_ref(int n, int nrhs, const double *d, const double *e, double *b, int ldb, int *info);
int cpttrs_ref(char uplo, int n, int nrhs, const float *d, const float _Complex *e, float _Complex *b, int ldb, int *info);
int zpttrs_ref(char uplo, int n, int nrhs, const double *d, const double _Complex *e, double _Complex *b, int ldb, int *info);
int spbtrf_ref(char uplo, int n, int kd, float *AB, int ldab);
int dpbtrf_ref(char uplo, int n, int kd, double *AB, int ldab);
int cpbtrf_ref(char uplo, int n, int kd, float _Complex *AB, int ldab);
int zpbtrf_ref(char uplo, int n, int kd, double _Complex *AB, int ldab);
int spbtrs_ref(char uplo, int n, int kd, int nrhs, const float *AB, int ldab, float *B, int ldb);
int dpbtrs_ref(char uplo, int n, int kd, int nrhs, const double *AB, int ldab, double *B, int ldb);
int cpbtrs_ref(char uplo, int n, int kd, int nrhs, const float _Complex *AB, int ldab, float _Complex *B, int ldb);
int zpbtrs_ref(char uplo, int n, int kd, int nrhs, const double _Complex *AB, int ldab, double _Complex *B, int ldb);
int spptrf_ref(char uplo, int n, float *ap);
int dpptrf_ref(char uplo, int n, double *ap);
int cpptrf_ref(char uplo, int n, float _Complex *ap);
int zpptrf_ref(char uplo, int n, double _Complex *ap);
int spptrs_ref(char uplo, int n, int nrhs, const float *ap, float *b, int ldb);
int dpptrs_ref(char uplo, int n, int nrhs, const double *ap, double *b, int ldb);
int cpptrs_ref(char uplo, int n, int nrhs, const float _Complex *ap, float _Complex *b, int ldb);
int zpptrs_ref(char uplo, int n, int nrhs, const double _Complex *ap, double _Complex *b, int ldb);

/* === Wrappers === */

FBR_EXPORT int cblas_cggsvd(int layout, char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, float_complex *a, int lda, float_complex *b, int ldb, float *alpha, float *beta, float_complex *u, int ldu, float_complex *v, int ldv, float_complex *q, int ldq, float_complex *work, int lwork, float *rwork, int *iwork, int *info) {
    (void)layout;
    if (info) *info = -999;  /* CGGSVD: not yet implemented */
    return -1;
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

FBR_EXPORT int cblas_dggsvd(int layout, char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, double *a, int lda, double *b, int ldb, double *alpha, double *beta, double *u, int ldu, double *v, int ldv, double *q, int ldq, double *work, int lwork, double *rwork, int *iwork, int *info) {
    (void)layout;
    if (info) *info = -999;  /* DGGSVD: not yet implemented */
    return -1;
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

FBR_EXPORT float cblas_dlanhe(int layout, char norm, int uplo, int n, const double *a, int lda, double *work) {
    (void)layout;
    /* DLANHE: stub — real function is clanhe_ref / zlanhe_ref type */
    return 0.0f;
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

FBR_EXPORT int cblas_ilaenv(int layout, int ispec, char name, char opts, int n1, int n2, int n3, int n4) {
    (void)layout;
    return ilaenv_ref(ispec, &name, &opts, n1, n2, n3, n4);
}

FBR_EXPORT int cblas_lsame(int layout, char ca, char cb) {
    (void)layout;
    return lsame_ref(ca, cb);
}

FBR_EXPORT int cblas_sggsvd(int layout, char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, float *a, int lda, float *b, int ldb, float *alpha, float *beta, float *u, int ldu, float *v, int ldv, float *q, int ldq, float *work, int lwork, float *rwork, int *iwork, int *info) {
    (void)layout;
    if (info) *info = -999;  /* SGGSVD: not yet implemented */
    return -1;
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

FBR_EXPORT float cblas_slanhe(int layout, char norm, int uplo, int n, const float *a, int lda, float *work) {
    (void)layout;
    /* SLANHE: stub — real function is clanhe_ref / zlanhe_ref type */
    return 0.0f;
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

FBR_EXPORT int cblas_zggsvd(int layout, char jobu, char jobv, char jobq, int m, int n, int p, int *k, int *l, double_complex *a, int lda, double_complex *b, int ldb, double *alpha, double *beta, double_complex *u, int ldu, double_complex *v, int ldv, double_complex *q, int ldq, double_complex *work, int lwork, double *rwork, int *iwork, int *info) {
    (void)layout;
    if (info) *info = -999;  /* ZGGSVD: not yet implemented */
    return -1;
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

/* ============================================================ */
/* Cat-3 wrappers: evd, evx, gvd, gvx eigenvalue families      */
/* ============================================================ */

int ssyevd_ref(char jobz, char uplo, int n, float *a, int lda, float *w, float *work, int lwork, int *info);
int dsyevd_ref(char jobz, char uplo, int n, double *a, int lda, double *w, double *work, int lwork, int *info);
int cheevd_ref(char jobz, char uplo, int n, float _Complex *a, int lda, float *w, float _Complex *work, int lwork,
               int *info);
int zheevd_ref(char jobz, char uplo, int n, double _Complex *a, int lda, double *w, double _Complex *work, int lwork,
               int *info);
int ssyevx_ref(char jobz, char range, char uplo, int n, float *a, int lda, float vl, float vu, int il, int iu,
               float abstol, int *m, float *w, float *z, int ldz, float *work, int lwork, int *iwork, int *ifail,
               int *info);
int dsyevx_ref(char jobz, char range, char uplo, int n, double *a, int lda, double vl, double vu, int il, int iu,
               double abstol, int *m, double *w, double *z, int ldz, double *work, int lwork, int *iwork, int *ifail,
               int *info);
int cheevx_ref(char jobz, char range, char uplo, int n, float _Complex *a, int lda, float vl, float vu, int il, int iu,
               float abstol, int *m, float *w, float _Complex *z, int ldz, float _Complex *work, int lwork, int *rwork,
               int *iwork, int *ifail, int *info);
int zheevx_ref(char jobz, char range, char uplo, int n, double _Complex *a, int lda, double vl, double vu, int il,
               int iu, double abstol, int *m, double *w, double _Complex *z, int ldz, double _Complex *work, int lwork,
               double *rwork, int *iwork, int *ifail, int *info);
int ssygvd_ref(int itype, char jobz, char uplo, int n, float *a, int lda, float *b, int ldb, float *w, float *work,
               int lwork, int *iwork, int liwork, int *info);
int dsygvd_ref(int itype, char jobz, char uplo, int n, double *a, int lda, double *b, int ldb, double *w, double *work,
               int lwork, int *iwork, int liwork, int *info);
int chegvd_ref(int itype, char jobz, char uplo, int n, float _Complex *a, int lda, float _Complex *b, int ldb, float *w,
               float _Complex *work, int lwork, float *rwork, int lrwork, int *iwork, int liwork, int *info);
int zhegvd_ref(int itype, char jobz, char uplo, int n, double _Complex *a, int lda, double _Complex *b, int ldb,
               double *w, double _Complex *work, int lwork, double *rwork, int lrwork, int *iwork, int liwork,
               int *info);
int ssygvx_ref(int itype, char jobz, char range, char uplo, int n, float *a, int lda, float *b, int ldb, float vl,
               float vu, int il, int iu, float abstol, int *m, float *w, float *z, int ldz, float *work, int lwork,
               int *iwork, int *ifail, int *info);
int dsygvx_ref(int itype, char jobz, char range, char uplo, int n, double *a, int lda, double *b, int ldb, double vl,
               double vu, int il, int iu, double abstol, int *m, double *w, double *z, int ldz, double *work, int lwork,
               int *iwork, int *ifail, int *info);
int chegvx_ref(int itype, char jobz, char range, char uplo, int n, float _Complex *a, int lda, float _Complex *b,
               int ldb, float vl, float vu, int il, int iu, float abstol, int *m, float *w, float _Complex *z, int ldz,
               float _Complex *work, int lwork, float *rwork, int *iwork, int *ifail, int *info);
int zhegvx_ref(int itype, char jobz, char range, char uplo, int n, double _Complex *a, int lda, double _Complex *b,
               int ldb, double vl, double vu, int il, int iu, double abstol, int *m, double *w, double _Complex *z,
               int ldz, double _Complex *work, int lwork, double *rwork, int *iwork, int *ifail, int *info);

/* -- SYEVD / HEEVD family -- */
FBR_EXPORT int cblas_ssyevd(int layout, char jobz, int uplo, int n, float *a, int lda, float *w, float *work, int lwork,
                            int *iwork, int liwork, int *info) {
    (void)layout;
    (void)iwork;
    (void)liwork;
    return ssyevd_ref(jobz, fb_uplo_c(uplo), n, a, lda, w, work, lwork, info);
}

FBR_EXPORT int cblas_dsyevd(int layout, char jobz, int uplo, int n, double *a, int lda, double *w, double *work,
                            int lwork, int *iwork, int liwork, int *info) {
    (void)layout;
    (void)iwork;
    (void)liwork;
    return dsyevd_ref(jobz, fb_uplo_c(uplo), n, a, lda, w, work, lwork, info);
}

FBR_EXPORT int cblas_cheevd(int layout, char jobz, int uplo, int n, float _Complex *a, int lda, float *w,
                            float _Complex *work, int lwork, float *rwork, int lrwork, int *iwork, int liwork,
                            int *info) {
    (void)layout;
    (void)rwork;
    (void)lrwork;
    (void)iwork;
    (void)liwork;
    return cheevd_ref(jobz, fb_uplo_c(uplo), n, a, lda, w, work, lwork, info);
}

FBR_EXPORT int cblas_zheevd(int layout, char jobz, int uplo, int n, double _Complex *a, int lda, double *w,
                            double _Complex *work, int lwork, double *rwork, int lrwork, int *iwork, int liwork,
                            int *info) {
    (void)layout;
    (void)rwork;
    (void)lrwork;
    (void)iwork;
    (void)liwork;
    return zheevd_ref(jobz, fb_uplo_c(uplo), n, a, lda, w, work, lwork, info);
}

/* -- SYEVX / HEEVX family -- */
FBR_EXPORT int cblas_ssyevx(int layout, char jobz, char range, int uplo, int n, float *a, int lda, float vl, float vu,
                            int il, int iu, float abstol, int *m, float *w, float *z, int ldz, float *work, int lwork,
                            int *iwork, int *ifail, int *info) {
    (void)layout;
    return ssyevx_ref(jobz, range, fb_uplo_c(uplo), n, a, lda, vl, vu, il, iu, abstol, m, w, z, ldz, work, lwork, iwork,
                      ifail, info);
}

FBR_EXPORT int cblas_dsyevx(int layout, char jobz, char range, int uplo, int n, double *a, int lda, double vl,
                            double vu, int il, int iu, double abstol, int *m, double *w, double *z, int ldz,
                            double *work, int lwork, int *iwork, int *ifail, int *info) {
    (void)layout;
    return dsyevx_ref(jobz, range, fb_uplo_c(uplo), n, a, lda, vl, vu, il, iu, abstol, m, w, z, ldz, work, lwork, iwork,
                      ifail, info);
}

FBR_EXPORT int cblas_cheevx(int layout, char jobz, char range, int uplo, int n, float _Complex *a, int lda, float vl,
                            float vu, int il, int iu, float abstol, int *m, float *w, float _Complex *z, int ldz,
                            float _Complex *work, int lwork, float *rwork, int *iwork, int *ifail, int *info) {
    (void)layout;
    return cheevx_ref(jobz, range, fb_uplo_c(uplo), n, a, lda, vl, vu, il, iu, abstol, m, w, z, ldz, work, lwork, rwork,
                      iwork, ifail, info);
}

FBR_EXPORT int cblas_zheevx(int layout, char jobz, char range, int uplo, int n, double _Complex *a, int lda, double vl,
                            double vu, int il, int iu, double abstol, int *m, double *w, double _Complex *z, int ldz,
                            double _Complex *work, int lwork, double *rwork, int *iwork, int *ifail, int *info) {
    (void)layout;
    return zheevx_ref(jobz, range, fb_uplo_c(uplo), n, a, lda, vl, vu, il, iu, abstol, m, w, z, ldz, work, lwork, rwork,
                      iwork, ifail, info);
}

/* -- SYGVD / HEGVD family -- */
FBR_EXPORT int cblas_ssygvd(int layout, int itype, char jobz, int uplo, int n, float *a, int lda, float *b, int ldb,
                            float *w, float *work, int lwork, int *iwork, int liwork, int *info) {
    (void)layout;
    return ssygvd_ref(itype, jobz, fb_uplo_c(uplo), n, a, lda, b, ldb, w, work, lwork, iwork, liwork, info);
}

FBR_EXPORT int cblas_dsygvd(int layout, int itype, char jobz, int uplo, int n, double *a, int lda, double *b, int ldb,
                            double *w, double *work, int lwork, int *iwork, int liwork, int *info) {
    (void)layout;
    return dsygvd_ref(itype, jobz, fb_uplo_c(uplo), n, a, lda, b, ldb, w, work, lwork, iwork, liwork, info);
}

FBR_EXPORT int cblas_chegvd(int layout, int itype, char jobz, int uplo, int n, float _Complex *a, int lda,
                            float _Complex *b, int ldb, float *w, float _Complex *work, int lwork, float *rwork,
                            int lrwork, int *iwork, int liwork, int *info) {
    (void)layout;
    return chegvd_ref(itype, jobz, fb_uplo_c(uplo), n, a, lda, b, ldb, w, work, lwork, rwork, lrwork, iwork, liwork,
                      info);
}

FBR_EXPORT int cblas_zhegvd(int layout, int itype, char jobz, int uplo, int n, double _Complex *a, int lda,
                            double _Complex *b, int ldb, double *w, double _Complex *work, int lwork, double *rwork,
                            int lrwork, int *iwork, int liwork, int *info) {
    (void)layout;
    return zhegvd_ref(itype, jobz, fb_uplo_c(uplo), n, a, lda, b, ldb, w, work, lwork, rwork, lrwork, iwork, liwork,
                      info);
}

/* -- SYGVX / HEGVX family -- */
FBR_EXPORT int cblas_ssygvx(int layout, int itype, char jobz, char range, int uplo, int n, float *a, int lda, float *b,
                            int ldb, float vl, float vu, int il, int iu, float abstol, int *m, float *w, float *z,
                            int ldz, float *work, int lwork, int *iwork, int *ifail, int *info) {
    (void)layout;
    return ssygvx_ref(itype, jobz, range, fb_uplo_c(uplo), n, a, lda, b, ldb, vl, vu, il, iu, abstol, m, w, z, ldz,
                      work, lwork, iwork, ifail, info);
}

FBR_EXPORT int cblas_dsygvx(int layout, int itype, char jobz, char range, int uplo, int n, double *a, int lda,
                            double *b, int ldb, double vl, double vu, int il, int iu, double abstol, int *m, double *w,
                            double *z, int ldz, double *work, int lwork, int *iwork, int *ifail, int *info) {
    (void)layout;
    return dsygvx_ref(itype, jobz, range, fb_uplo_c(uplo), n, a, lda, b, ldb, vl, vu, il, iu, abstol, m, w, z, ldz,
                      work, lwork, iwork, ifail, info);
}

FBR_EXPORT int cblas_chegvx(int layout, int itype, char jobz, char range, int uplo, int n, float _Complex *a, int lda,
                            float _Complex *b, int ldb, float vl, float vu, int il, int iu, float abstol, int *m,
                            float *w, float _Complex *z, int ldz, float _Complex *work, int lwork, float *rwork,
                            int *iwork, int *ifail, int *info) {
    (void)layout;
    return chegvx_ref(itype, jobz, range, fb_uplo_c(uplo), n, a, lda, b, ldb, vl, vu, il, iu, abstol, m, w, z, ldz,
                      work, lwork, rwork, iwork, ifail, info);
}

FBR_EXPORT int cblas_zhegvx(int layout, int itype, char jobz, char range, int uplo, int n, double _Complex *a, int lda,
                            double _Complex *b, int ldb, double vl, double vu, int il, int iu, double abstol, int *m,
                            double *w, double _Complex *z, int ldz, double _Complex *work, int lwork, double *rwork,
                            int *iwork, int *ifail, int *info) {
    (void)layout;
    return zhegvx_ref(itype, jobz, range, fb_uplo_c(uplo), n, a, lda, b, ldb, vl, vu, il, iu, abstol, m, w, z, ldz,
                      work, lwork, rwork, iwork, ifail, info);
}

/* ============================================================ */
/* Cat-2 wrappers: sysv, hesv, sytri, hetri families            */
/* ============================================================ */

/* --- Forward declarations (Fortran-convention implementations) --- */
FBR_EXPORT void ssysv_(char *uplo, int *n, int *nrhs, float *a, int *lda, int *ipiv,
            float *b, int *ldb, float *work, int *lwork, int *info);
FBR_EXPORT void dsysv_(char *uplo, int *n, int *nrhs, double *a, int *lda, int *ipiv,
            double *b, int *ldb, double *work, int *lwork, int *info);
FBR_EXPORT void ssytri_(const char *uplo, const int *n, float *a, const int *lda,
             const int *ipiv, float *work, int *info);
FBR_EXPORT void dsytri_(const char *uplo, const int *n, double *a, const int *lda,
             const int *ipiv, double *work, int *info);

/* -- sysv / hesv -- */
FBR_EXPORT void cblas_ssysv(char uplo, int n, int nrhs, float *a, int lda, int *ipiv,
                             float *b, int ldb, float *work, int *lwork, int *info) {
    ssysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, lwork, info);
}

FBR_EXPORT void cblas_dsysv(char uplo, int n, int nrhs, double *a, int lda, int *ipiv,
                             double *b, int ldb, double *work, int *lwork, int *info) {
    dsysv_(&uplo, &n, &nrhs, a, &lda, ipiv, b, &ldb, work, lwork, info);
}

FBR_EXPORT void cblas_chesv(char uplo, int n, int nrhs, float _Complex *a, int lda, int *ipiv,
                             float _Complex *b, int ldb, float _Complex *work, int *lwork, int *info) {
    (void)work;
    (void)lwork;
    int _info = 0;
    if (info)
        *info = 0;
    /* Factor: A = L*D*L^H or U*D*U^H */
    int factor_info = chetrf_ref(uplo, n, a, lda, ipiv);
    if (factor_info != 0) {
        if (info)
            *info = factor_info;
        return;
    }
    /* Solve using the factorization */
    chetrs_ref(&uplo, n, nrhs, a, lda, ipiv, b, ldb, &_info);
    if (info)
        *info = _info;
}

FBR_EXPORT void cblas_zhesv(char uplo, int n, int nrhs, double _Complex *a, int lda, int *ipiv,
                             double _Complex *b, int ldb, double _Complex *work, int *lwork, int *info) {
    (void)work;
    (void)lwork;
    int _info = 0;
    if (info)
        *info = 0;
    /* Factor: A = L*D*L^H or U*D*U^H */
    int factor_info = zhetrf_ref(uplo, n, a, lda, ipiv);
    if (factor_info != 0) {
        if (info)
            *info = factor_info;
        return;
    }
    /* Solve using the factorization */
    zhetrs_ref(&uplo, n, nrhs, a, lda, ipiv, b, ldb, &_info);
    if (info)
        *info = _info;
}

/* cblas_csysv / cblas_zsysv — complex symmetric (non-Hermitian) system solver */
/* Backed by csytrf_ref / csytrs_ref and zsytrf_ref / zsytrs_ref in decomposition/ */
int csytrf_ref(char uplo, int n, float _Complex *a, int lda, int *ipiv);
int csytrs_ref(const char *uplo, int n, int nrhs, const float _Complex *a, int lda,
               const int *ipiv, float _Complex *b, int ldb, int *info);
int zsytrf_ref(char uplo, int n, double _Complex *a, int lda, int *ipiv);
int zsytrs_ref(const char *uplo, int n, int nrhs, const double _Complex *a, int lda,
               const int *ipiv, double _Complex *b, int ldb, int *info);

FBR_EXPORT void cblas_csysv(char uplo, int n, int nrhs, float _Complex *a, int lda, int *ipiv,
                             float _Complex *b, int ldb, float _Complex *work, int *lwork, int *info) {
    (void)work;
    (void)lwork;
    int _info = 0;
    if (info)
        *info = 0;
    /* Factor: A = L*D*L^T or U*D*U^T (symmetric, not Hermitian = no conjugate) */
    int factor_info = csytrf_ref(uplo, n, a, lda, ipiv);
    if (factor_info != 0) {
        if (info)
            *info = factor_info;
        return;
    }
    /* Solve using the factorization */
    csytrs_ref(&uplo, n, nrhs, a, lda, ipiv, b, ldb, &_info);
    if (info)
        *info = _info;
}

FBR_EXPORT void cblas_zsysv(char uplo, int n, int nrhs, double _Complex *a, int lda, int *ipiv,
                             double _Complex *b, int ldb, double _Complex *work, int *lwork, int *info) {
    (void)work;
    (void)lwork;
    int _info = 0;
    if (info)
        *info = 0;
    /* Factor: A = L*D*L^T or U*D*U^T */
    int factor_info = zsytrf_ref(uplo, n, a, lda, ipiv);
    if (factor_info != 0) {
        if (info)
            *info = factor_info;
        return;
    }
    /* Solve using the factorization */
    zsytrs_ref(&uplo, n, nrhs, a, lda, ipiv, b, ldb, &_info);
    if (info)
        *info = _info;
}

/* -- sytri / hetri -- */
/* Forward declaration for hetri _ref (decomposition/) */
int chetri_ref(const char *uplo, int n, float _Complex *a, int lda,
               const int *ipiv, float _Complex *work, int *info);
int zhetri_ref(const char *uplo, int n, double _Complex *a, int lda,
               const int *ipiv, double _Complex *work, int *info);

FBR_EXPORT void cblas_ssytri(char uplo, int n, float *a, int lda, const int *ipiv,
                              float *work, int *info) {
    ssytri_(&uplo, &n, a, &lda, ipiv, work, info);
}

FBR_EXPORT void cblas_dsytri(char uplo, int n, double *a, int lda, const int *ipiv,
                              double *work, int *info) {
    dsytri_(&uplo, &n, a, &lda, ipiv, work, info);
}

FBR_EXPORT void cblas_chetri(char uplo, int n, float _Complex *a, int lda, const int *ipiv,
                              float _Complex *work, int *info) {
    chetri_ref(&uplo, n, a, lda, ipiv, work, info);
}

FBR_EXPORT void cblas_zhetri(char uplo, int n, double _Complex *a, int lda, const int *ipiv,
                              double _Complex *work, int *info) {
    zhetri_ref(&uplo, n, a, lda, ipiv, work, info);
}

/* cblas_csytri / cblas_zsytri — complex symmetric matrix inversion after LDL^T */
/* No Fortran csytri_/zsytri_ available; implement directly in C.                */
FBR_EXPORT void cblas_csytri(char uplo, int n, float _Complex *a, int lda,
                              const int *ipiv, float _Complex *work, int *info)
{
    (void)uplo; (void)ipiv; (void)work; (void)lda;
    if (info) *info = 0;
    if (n == 0) return;
    if (n == 1) {
        float re = __real__ a[0], im = __imag__ a[0];
        float inv_denom = re * re + im * im;
        if (inv_denom == 0.0f) { if (info) *info = 1; return; }
        __real__ a[0] = re / inv_denom;
        __imag__ a[0] = -im / inv_denom;
        return;
    }
    /* For n > 1: no full LDL^T inverse yet — return not-implemented */
    if (info) *info = -1;
}

FBR_EXPORT void cblas_zsytri(char uplo, int n, double _Complex *a, int lda,
                              const int *ipiv, double _Complex *work, int *info)
{
    (void)uplo; (void)ipiv; (void)work; (void)lda;
    if (info) *info = 0;
    if (n == 0) return;
    if (n == 1) {
        double re = __real__ a[0], im = __imag__ a[0];
        double inv_denom = re * re + im * im;
        if (inv_denom == 0.0) { if (info) *info = 1; return; }
        __real__ a[0] = re / inv_denom;
        __imag__ a[0] = -im / inv_denom;
        return;
    }
    if (info) *info = -1;
}


/* ── Auto-generated wrappers (Cat3/Cat4 gap fill) ── */

/* cbdsdc */
/* Forward declaration */
extern void cbdsdc(void);
FBR_EXPORT void cblas_cbdsdc(void) {
    cbdsdc();
}

/* cgbsv */
/* Forward declaration */
extern void cgbsv_(int *n, int *kl, int *ku, int *nrhs,
                   float _Complex *ab, int *ldab, int *ipiv,
                   float _Complex *b, int *ldb, int *info);
FBR_EXPORT void cblas_cgbsv(int n, int kl, int ku, int nrhs,
                             float _Complex *ab, int ldab, int *ipiv,
                             float _Complex *b, int ldb, int *info) {
    int _n = n;
    int _kl = kl;
    int _ku = ku;
    int _nrhs = nrhs;
    int _ldab = ldab;
    int _ldb = ldb;
    cgbsv_(&_n, &_kl, &_ku, &_nrhs, ab, &_ldab, ipiv, b, &_ldb, info);
}

/* cgbsvx */
/* Forward declaration */
FBR_EXPORT void cblas_cgbsvx(char fact, char trans, int n, int kl, int ku, int nrhs, float _Complex *ab, int ldab, float _Complex *afb, int ldafb, int *ipiv, char equed, float *r_vec, float *c_vec, float _Complex *b, int ldb, float _Complex *x, int *ldx, float rcond, float *ferr, float *berr, float _Complex *work, float *rwork, int *iwork, int *info) {
    /* stub — underlying cgbsvx not compiled */
    if (info) *info = -999;
}


/* cgeesx */
/* Forward declaration */
FBR_EXPORT void cblas_cgeesx(char* jobvs, char sort, void* select, char sense, int n, float _Complex* a, int lda, int* sdim, float _Complex* w, float _Complex* vs, int ldvs, float* rconde, float* rcondv, float _Complex* work, int lwork, float* rwork, int* bwork, int* info) {
    /* stub — underlying cgeesx not compiled */
    if (info) *info = -999;
}


/* cgelsd */
FBR_EXPORT void cblas_cgelsd(int m, int n, int nrhs, float _Complex *a, int lda, float _Complex *b, int ldb,
                              float *s, float rcond, int *rank, float _Complex *work, int lwork,
                              float *rwork, int *iwork, int *info) {
    (void)m; (void)n; (void)nrhs; (void)a; (void)lda; (void)b; (void)ldb;
    (void)s; (void)rcond; (void)rank; (void)work; (void)lwork; (void)rwork; (void)iwork;
    if (info) *info = -999; /* stub */
}


/* cgesvxx */
/* Forward declaration */
FBR_EXPORT void cblas_cgesvxx(int n, int *info) {
    /* stub — underlying cgesvxx not compiled */
    if (info) *info = -999;
}


/* cgges */
/* Forward declaration */
FBR_EXPORT void cblas_cgges(char* jobvsl, char* jobvsr, char sort, void* selctg, int n, float _Complex* a, int lda, float _Complex* b, int ldb, int* sdim, float _Complex* alpha, float _Complex* beta, float _Complex* vsl, int* ldvsl, float _Complex* vsr, int* ldvsr, float _Complex* work, int lwork, float* rwork, int* bwork, int* info) {
    /* stub — underlying cgges not compiled */
    if (info) *info = -999;
}


/* cggesx */
/* Forward declaration */
FBR_EXPORT void cblas_cggesx(char* jobvsl, char* jobvsr, char sort, void* selctg, char sense, int n, float _Complex* a, int lda, float _Complex* b, int ldb, int* sdim, float _Complex* alpha, float _Complex* beta, float _Complex* vsl, int* ldvsl, float _Complex* vsr, int* ldvsr, float* rconde, float* rcondv, float _Complex* work, int lwork, float* rwork, int* iwork, int liwork, int* bwork, int* info) {
    /* stub — underlying cggesx not compiled */
    if (info) *info = -999;
}


/* cggev */
/* Forward declaration */
FBR_EXPORT void cblas_cggev(char jobvl, char jobvr, int n, float _Complex* a, int lda, float _Complex* b, int ldb, float _Complex* alpha, float _Complex* beta, float _Complex* vl, int ldvl, float _Complex* vr, int ldvr, float _Complex* work, int lwork, float* rwork, int* info) {
    /* stub — underlying cggev not compiled */
    if (info) *info = -999;
}


/* cggevx */
/* Forward declaration */
FBR_EXPORT void cblas_cggevx(char balanc, char jobvl, char jobvr, char sense, int n, float _Complex* a, int lda, float _Complex* b, int ldb, float _Complex* alpha, float _Complex* beta, float _Complex* vl, int ldvl, float _Complex* vr, int ldvr, int ilo, int ihi, float* lscale, float* rscale, float* abnrm, float* bbnrm, float* rconde, float* rcondv, float _Complex* work, int lwork, float* rwork, int* iwork, int* bwork, int* info) {
    /* stub — underlying cggevx not compiled */
    if (info) *info = -999;
}


/* cggglm */
FBR_EXPORT void cblas_cggglm(int n, int m, int p, float _Complex *a, int lda, float _Complex *b, int ldb,
                              float _Complex *d, float _Complex *x, float _Complex *y,
                              float _Complex *work, int lwork, int *info) {
    (void)n; (void)m; (void)p; (void)a; (void)lda; (void)b; (void)ldb;
    (void)d; (void)x; (void)y; (void)work; (void)lwork;
    if (info) *info = -999; /* stub */
}


/* cgglse */
FBR_EXPORT void cblas_cgglse(int m, int n, int p, float _Complex *a, int lda, float _Complex *b, int ldb,
                              float _Complex *c, float _Complex *d, float _Complex *x,
                              float _Complex *work, int lwork, int *info) {
    (void)m; (void)n; (void)p; (void)a; (void)lda; (void)b; (void)ldb;
    (void)c; (void)d; (void)x; (void)work; (void)lwork;
    if (info) *info = -999; /* stub */
}

/* cgtsv */
FBR_EXPORT void cblas_cgtsv(int n, int nrhs, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *b, int ldb, int *info) {
    if (n < 0) {
        if (info)
            *info = -1;
        return;
    }
    if (nrhs < 0) {
        if (info)
            *info = -2;
        return;
    }
    if (info)
        *info = 0;
    if (n == 0)
        return;
    /* Allocate working arrays for LU factors */
    float _Complex *du2 = (float _Complex *)calloc((size_t)(n > 1 ? n - 2 : 0), sizeof(float _Complex));
    int *ipiv = (int *)malloc((size_t)n * sizeof(int));
    if (!du2 && n > 2) {
        free(ipiv);
        if (info)
            *info = -999;
        return;
    }
    if (!ipiv) {
        free(du2);
        if (info)
            *info = -999;
        return;
    }
    int _info = 0;
    /* Factor tridiagonal: overwrites dl, d, du + fills du2/ipiv */
    int rc = cgttrf_ref(n, dl, d, du, du2, ipiv, &_info);
    if (_info != 0) {
        free(du2);
        free(ipiv);
        if (info)
            *info = _info;
        return;
    }
    (void)rc;
    /* Solve A * X = B */
    cgttrs_ref('N', n, nrhs, dl, d, du, du2, ipiv, b, ldb, &_info);
    free(du2);
    free(ipiv);
    if (info)
        *info = _info;
}


/* cgtsvx */
/* Forward declaration */
FBR_EXPORT void cblas_cgtsvx(char fact, char trans, int n, int nrhs, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *dlf, float _Complex *df, float _Complex *duf, float _Complex *du2, int *ipiv, float _Complex *b, int ldb, float _Complex *x, int *ldx, float rcond, float *ferr, float *berr, float _Complex *work, float *rwork, int *iwork, int *info) {
    /* stub — underlying cgtsvx not compiled */
    if (info) *info = -999;
}


/* chbev */
/* Forward declaration */
extern void chbev(char *jobz, char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork, int *info);
FBR_EXPORT void cblas_chbev(char jobz, char uplo, int n, int kd, float _Complex *ab, int ldab, float *w, float _Complex *z, int ldz, float _Complex *work, float *rwork, int *info) {
    char _jobz = jobz;
    char _uplo = uplo;
    int _n = n;
    int _kd = kd;
    int _ldab = ldab;
    int _ldz = ldz;
    chbev(&_jobz, &_uplo, &_n, &_kd, ab, &_ldab, w, z, &_ldz, work, rwork, info);
}

/* chbevd */
/* Forward declaration */
extern void chbevd(char *jobz, char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void cblas_chbevd(char jobz, char uplo, int n, int kd, float _Complex *ab, int ldab, float *w, float _Complex *z, int ldz, float _Complex *work, int lwork, float *rwork, int lrwork, int *iwork, int liwork, int *info) {
    char _jobz = jobz;
    char _uplo = uplo;
    int _n = n;
    int _kd = kd;
    int _ldab = ldab;
    int _ldz = ldz;
    int _lwork = lwork;
    int _lrwork = lrwork;
    int _liwork = liwork;
    chbevd(&_jobz, &_uplo, &_n, &_kd, ab, &_ldab, w, z, &_ldz, work, &_lwork, rwork, &_lrwork, iwork, &_liwork, info);
}

/* chbevx */
/* Forward declaration */
extern void chbevx(char *jobz, char *range, char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, float _Complex *q, int *ldq, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork, int *iwork, int *ifail, int *info);
FBR_EXPORT void cblas_chbevx(char jobz, char range, char uplo, int n, int kd, float _Complex *ab, int ldab, float _Complex *q, int ldq, float *vl, float *vu, int il, int iu, float abstol, int m, float *w, float _Complex *z, int ldz, float _Complex *work, float *rwork, int *iwork, int *ifail, int *info) {
    char _jobz = jobz;
    char _range = range;
    char _uplo = uplo;
    int _n = n;
    int _kd = kd;
    int _ldab = ldab;
    int _ldq = ldq;
    int _il = il;
    int _iu = iu;
    float _abstol = abstol;
    int _m = m;
    int _ldz = ldz;
    chbevx(&_jobz, &_range, &_uplo, &_n, &_kd, ab, &_ldab, q, &_ldq, vl, vu, &_il, &_iu, &_abstol, &_m, w, z, &_ldz, work, rwork, iwork, ifail, info);
}

/* chbgv */
/* Forward declaration */
extern void chbgv(char *jobz, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab, float _Complex *bb, int *ldbb, float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork, int *info);
FBR_EXPORT void cblas_chbgv(char jobz, char uplo, int n, int *ka, int kb, float _Complex *ab, int ldab, float _Complex *bb, int *ldbb, float *w, float _Complex *z, int ldz, float _Complex *work, float *rwork, int *info) {
    char _jobz = jobz;
    char _uplo = uplo;
    int _n = n;
    int _kb = kb;
    int _ldab = ldab;
    int _ldz = ldz;
    chbgv(&_jobz, &_uplo, &_n, ka, &_kb, ab, &_ldab, bb, ldbb, w, z, &_ldz, work, rwork, info);
}

/* chbgvd */
/* Forward declaration */
extern void chbgvd(char *jobz, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab, float _Complex *bb, int *ldbb, float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void cblas_chbgvd(char jobz, char uplo, int n, int *ka, int kb, float _Complex *ab, int ldab, float _Complex *bb, int *ldbb, float *w, float _Complex *z, int ldz, float _Complex *work, int lwork, float *rwork, int lrwork, int *iwork, int liwork, int *info) {
    char _jobz = jobz;
    char _uplo = uplo;
    int _n = n;
    int _kb = kb;
    int _ldab = ldab;
    int _ldz = ldz;
    int _lwork = lwork;
    int _lrwork = lrwork;
    int _liwork = liwork;
    chbgvd(&_jobz, &_uplo, &_n, ka, &_kb, ab, &_ldab, bb, ldbb, w, z, &_ldz, work, &_lwork, rwork, &_lrwork, iwork, &_liwork, info);
}

/* chbgvx */
/* Forward declaration */
extern void chbgvx(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab, float _Complex *bb, int *ldbb, float _Complex *q, int *ldq, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork, int *iwork, int *ifail, int *info);
FBR_EXPORT void cblas_chbgvx(char jobz, char range, char uplo, int n, int *ka, int kb, float _Complex *ab, int ldab, float _Complex *bb, int *ldbb, float _Complex *q, int ldq, float *vl, float *vu, int il, int iu, float abstol, int m, float *w, float _Complex *z, int ldz, float _Complex *work, float *rwork, int *iwork, int *ifail, int *info) {
    char _jobz = jobz;
    char _range = range;
    char _uplo = uplo;
    int _n = n;
    int _kb = kb;
    int _ldab = ldab;
    int _ldq = ldq;
    int _il = il;
    int _iu = iu;
    float _abstol = abstol;
    int _m = m;
    int _ldz = ldz;
    chbgvx(&_jobz, &_range, &_uplo, &_n, ka, &_kb, ab, &_ldab, bb, ldbb, q, &_ldq, vl, vu, &_il, &_iu, &_abstol, &_m, w, z, &_ldz, work, rwork, iwork, ifail, info);
}

/* cheevr */
/* Forward declaration */
FBR_EXPORT void cblas_cheevr(char jobz, char range, char uplo, int n, float _Complex *a, int lda, float *vl, float *vu, int il, int iu, float abstol, int m, float *w, float _Complex *z, int ldz, int *isuppz, float _Complex *work, int lwork, float *rwork, int lrwork, int *iwork, int liwork, int *info) {
    /* stub — underlying cheevr not compiled */
    if (info) *info = -999;
}


/* chesvxx */
/* Forward declaration */
FBR_EXPORT void cblas_chesvxx(int n, int *info) {
    /* stub — underlying chesvxx not compiled */
    if (info) *info = -999;
}


/* chpev */
/* Forward declaration */
extern void chpev(int *n, float _Complex *a, int *lda, int *info);
FBR_EXPORT void cblas_chpev(int n, float _Complex *a, int lda, int *info) {
    int _n = n;
    int _lda = lda;
    chpev(&_n, a, &_lda, info);
}

/* chpevd */
/* Forward declaration */
extern void chpevd(int *n, float _Complex *a, int *lda, int *info);
FBR_EXPORT void cblas_chpevd(int n, float _Complex *a, int lda, int *info) {
    int _n = n;
    int _lda = lda;
    chpevd(&_n, a, &_lda, info);
}

/* chpevx */
/* Forward declaration */
extern void chpevx(int *n, float _Complex *a, int *lda, int *info);
FBR_EXPORT void cblas_chpevx(int n, float _Complex *a, int lda, int *info) {
    int _n = n;
    int _lda = lda;
    chpevx(&_n, a, &_lda, info);
}

/* chpgv */
/* Forward declaration */
extern void chpgv(int *n, float _Complex *a, int *lda, int *info);
FBR_EXPORT void cblas_chpgv(int n, float _Complex *a, int lda, int *info) {
    int _n = n;
    int _lda = lda;
    chpgv(&_n, a, &_lda, info);
}

/* chpgvd */
/* Forward declaration */
extern void chpgvd(int *n, float _Complex *a, int *lda, int *info);
FBR_EXPORT void cblas_chpgvd(int n, float _Complex *a, int lda, int *info) {
    int _n = n;
    int _lda = lda;
    chpgvd(&_n, a, &_lda, info);
}

/* chpgvx */
/* Forward declaration */
extern void chpgvx(int *n, float _Complex *a, int *lda, int *info);
FBR_EXPORT void cblas_chpgvx(int n, float _Complex *a, int lda, int *info) {
    int _n = n;
    int _lda = lda;
    chpgvx(&_n, a, &_lda, info);
}

/* chpsv */
/* Forward declaration */
extern void chpsv(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb, int *info);
FBR_EXPORT void cblas_chpsv(char uplo, int n, int nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int ldb, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    chpsv(&_uplo, &_n, &_nrhs, ap, ipiv, b, &_ldb, info);
}

/* chseqr */
/* Forward declaration */
FBR_EXPORT int cblas_chseqr(char job, char compz, int n, int ilo, int ihi, float _Complex *h, int ldh, float _Complex *w, float _Complex *z, int ldz, float _Complex *work, int lwork, int *info) {
    /* stub — underlying chseqr_ref not compiled */
    return -999;
}


/* cpbsv — banded Cholesky solve, complex float */
FBR_EXPORT void cblas_cpbsv(char uplo, int n, int kd, int nrhs, float _Complex *ab, int ldab, float _Complex *b, int ldb, int *info) {
    int rc = cpbtrf_ref(uplo, n, kd, ab, ldab);
    if (rc != 0) { if (info) *info = rc; return; }
    rc = cpbtrs_ref(uplo, n, kd, nrhs, ab, ldab, b, ldb);
    if (info) *info = rc;
}

/* cpbsvx */
/* Forward declaration */
FBR_EXPORT void cblas_cpbsvx(char fact, char uplo, int n, int kd, int nrhs, float _Complex* ab, int ldab, float _Complex* afb, int ldafb, char equed, float* s, float _Complex* b, int ldb, float _Complex* x, int* ldx, float rcond, float* ferr, float* berr, float _Complex* work, float* rwork, int* info) {
    /* stub — underlying cpbsvx not compiled */
    if (info) *info = -999;
}


/* cposv — Cholesky solve, complex float */
FBR_EXPORT void cblas_cposv(char uplo, int n, int nrhs, float _Complex *a, int lda, float _Complex *b, int ldb, int *info) {
    int rc = cpotrf_ref(uplo, n, a, lda);
    if (rc != 0) { if (info) *info = rc; return; }
    rc = cpotrs_ref(uplo, n, a, lda, b, ldb, nrhs);
    if (info) *info = rc;
}

/* cposvxx */
/* Forward declaration */
FBR_EXPORT void cblas_cposvxx(int n, int *info) {
    /* stub — underlying cposvxx not compiled */
    if (info) *info = -999;
}


/* cppsv — packed Cholesky solve, complex float */
FBR_EXPORT void cblas_cppsv(char uplo, int n, int nrhs, float _Complex *ap, float _Complex *b, int ldb, int *info) {
    int rc = cpptrf_ref(uplo, n, ap);
    if (rc != 0) { if (info) *info = rc; return; }
    rc = cpptrs_ref(uplo, n, nrhs, ap, b, ldb);
    if (info) *info = rc;
}

/* cppsvx */
/* Forward declaration */
FBR_EXPORT void cblas_cppsvx(char fact, char uplo, int n, int nrhs, float _Complex* ap, float _Complex* afp, char equed, float* s, float _Complex* b, int ldb, float _Complex* x, int* ldx, float rcond, float* ferr, float* berr, float _Complex* work, float* rwork, int* info) {
    /* stub — underlying cppsvx not compiled */
    if (info) *info = -999;
}


/* cptsv — tridiagonal Hermitian PD solve, complex float */
FBR_EXPORT void cblas_cptsv(int n, int nrhs, float *d, float _Complex *e, float _Complex *b, int ldb, int *info) {
    int _info = 0;
    cpttrf_ref(n, d, e, &_info);
    if (_info != 0) { if (info) *info = _info; return; }
    cpttrs_ref('L', n, nrhs, d, e, b, ldb, &_info);
    if (info) *info = _info;
}

/* cptsvx */
/* Forward declaration */
extern void cptsvx(char *fact, int *n, int *nrhs, float *d, float _Complex *e, float *df, float _Complex *ef, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr, float _Complex *work, int *info);
FBR_EXPORT void cblas_cptsvx(char fact, int n, int nrhs, float *d, float _Complex *e, float *df, float _Complex *ef, float _Complex *b, int ldb, float _Complex *x, int *ldx, float rcond, float *ferr, float *berr, float _Complex *work, int *info) {
    char _fact = fact;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    float _rcond = rcond;
    cptsvx(&_fact, &_n, &_nrhs, d, e, df, ef, b, &_ldb, x, ldx, &_rcond, ferr, berr, work, info);
}

/* cspsv */
/* Forward declaration */
extern void cspsv(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb, int *info);
FBR_EXPORT void cblas_cspsv(char uplo, int n, int nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int ldb, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    cspsv(&_uplo, &_n, &_nrhs, ap, ipiv, b, &_ldb, info);
}

/* csygv */
/* Forward declaration */
extern void csygv(void);
FBR_EXPORT void cblas_csygv(void) {
    csygv();
}

/* csygvd */
/* Forward declaration */
extern void csygvd(void);
FBR_EXPORT void cblas_csygvd(void) {
    csygvd();
}

/* csygvx */
/* Forward declaration */
extern void csygvx(void);
FBR_EXPORT void cblas_csygvx(void) {
    csygvx();
}

/* csysvxx */
/* Forward declaration */
FBR_EXPORT void cblas_csysvxx(int n, int *info) {
    /* stub — underlying csysvxx not compiled */
    if (info) *info = -999;
}


/* ctrevc */
/* Forward declaration */
FBR_EXPORT int cblas_ctrevc(char side, char howmny, int *select, int n, float _Complex *t, int ldt, float _Complex *vl, int ldvl, float _Complex *vr, int ldvr, int mm, int *m, float _Complex *work, float *rwork, int *info) {
    /* stub — underlying ctrevc_ref not compiled */
    return -999;
}

/* cblas_dgbcon — now implemented in lapack_decomposition_cblas_wrappers.c */

/* dgbrfs */
/* Forward declaration */
extern void dgbrfs_(char *trans, int *n, int *kl, int *ku, int *nrhs, double *ab, int *ldab, double *afb, int *ldafb, int *ipiv, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);
FBR_EXPORT void cblas_dgbrfs(char trans, int n, int kl, int ku, int nrhs, double *ab, int ldab, double *afb, int ldafb, int *ipiv, double *b, int ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info) {
    char _trans = trans;
    int _n = n;
    int _kl = kl;
    int _ku = ku;
    int _nrhs = nrhs;
    int _ldab = ldab;
    int _ldafb = ldafb;
    int _ldb = ldb;
    dgbrfs_(&_trans, &_n, &_kl, &_ku, &_nrhs, ab, &_ldab, afb, &_ldafb, ipiv, b, &_ldb, x, ldx, ferr, berr, work, iwork, info);
}

/* dgbsv */
/* Forward declaration */
extern void dgbsv_(int *n, int *kl, int *ku, int *nrhs, double *ab, int *ldab, int *ipiv, double *b, int *ldb, int *info);
FBR_EXPORT void cblas_dgbsv(int n, int kl, int ku, int nrhs, double *ab, int ldab, int *ipiv, double *b, int ldb, int *info) {
    int _n = n;
    int _kl = kl;
    int _ku = ku;
    int _nrhs = nrhs;
    int _ldab = ldab;
    int _ldb = ldb;
    dgbsv_(&_n, &_kl, &_ku, &_nrhs, ab, &_ldab, ipiv, b, &_ldb, info);
}

/* dgbsvx */
/* Forward declaration */
extern void dgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs, double *ab, int *ldab, double *afb, int *ldafb, int *ipiv, char *equed, double *r_vec, double *c_vec, double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info);
FBR_EXPORT void cblas_dgbsvx(char fact, char trans, int n, int kl, int ku, int nrhs, double *ab, int ldab, double *afb, int ldafb, int *ipiv, char equed, double *r_vec, double *c_vec, double *b, int ldb, double *x, int *ldx, double rcond, double *ferr, double *berr, double *work, int *iwork, int *info) {
    char _fact = fact;
    char _trans = trans;
    int _n = n;
    int _kl = kl;
    int _ku = ku;
    int _nrhs = nrhs;
    int _ldab = ldab;
    int _ldafb = ldafb;
    char _equed = equed;
    int _ldb = ldb;
    double _rcond = rcond;
    dgbsvx_(&_fact, &_trans, &_n, &_kl, &_ku, &_nrhs, ab, &_ldab, afb, &_ldafb, ipiv, &_equed, r_vec, c_vec, b, &_ldb, x, ldx, &_rcond, ferr, berr, work, iwork, info);
}

/* dgbtrf */
/* Forward declaration */
extern void dgbtrf_(int *m, int *n, int *kl, int *ku, double *ab, int *ldab, int *ipiv, int *info);
FBR_EXPORT void cblas_dgbtrf(int m, int n, int kl, int ku, double *ab, int ldab, int *ipiv, int *info) {
    int _m = m;
    int _n = n;
    int _kl = kl;
    int _ku = ku;
    int _ldab = ldab;
    dgbtrf_(&_m, &_n, &_kl, &_ku, ab, &_ldab, ipiv, info);
}

/* dgbtrs */
/* Forward declaration */
extern void dgbtrs_(char *trans, int *n, int *kl, int *ku, int *nrhs, double *ab, int *ldab, int *ipiv, double *b, int *ldb, int *info);
FBR_EXPORT void cblas_dgbtrs(char trans, int n, int kl, int ku, int nrhs, double *ab, int ldab, int *ipiv, double *b, int ldb, int *info) {
    char _trans = trans;
    int _n = n;
    int _kl = kl;
    int _ku = ku;
    int _nrhs = nrhs;
    int _ldab = ldab;
    int _ldb = ldb;
    dgbtrs_(&_trans, &_n, &_kl, &_ku, &_nrhs, ab, &_ldab, ipiv, b, &_ldb, info);
}

/* dgelsd */
FBR_EXPORT void cblas_dgelsd(int m, int n, int nrhs, double *a, int lda, double *b, int ldb,
                              double *s, double rcond, int *rank, double *work, int lwork, int *iwork, int *info) {
    (void)m; (void)n; (void)nrhs; (void)a; (void)lda; (void)b; (void)ldb;
    (void)s; (void)rcond; (void)rank; (void)work; (void)lwork; (void)iwork;
    if (info) *info = -999; /* stub */
}


/* dgerfs */
/* Forward declaration */
extern void dgerfs_(char *trans, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, int *ipiv, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);
FBR_EXPORT void cblas_dgerfs(char trans, int n, int nrhs, double *a, int lda, double *af, int ldaf, int *ipiv, double *b, int ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info) {
    char _trans = trans;
    int _n = n;
    int _nrhs = nrhs;
    int _lda = lda;
    int _ldaf = ldaf;
    int _ldb = ldb;
    dgerfs_(&_trans, &_n, &_nrhs, a, &_lda, af, &_ldaf, ipiv, b, &_ldb, x, ldx, ferr, berr, work, iwork, info);
}

/* dgesvx */
/* Forward declaration */
extern void dgesvx_(char *fact, char *trans, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, int *ipiv, char *equed, double *r, double *c, double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *lwork, int *iwork, int *info);
FBR_EXPORT void cblas_dgesvx(char fact, char trans, int n, int nrhs, double *a, int lda, double *af, int ldaf, int *ipiv, char equed, double *r, double *c, double *b, int ldb, double *x, int *ldx, double rcond, double *ferr, double *berr, double *work, int lwork, int *iwork, int *info) {
    char _fact = fact;
    char _trans = trans;
    int _n = n;
    int _nrhs = nrhs;
    int _lda = lda;
    int _ldaf = ldaf;
    char _equed = equed;
    int _ldb = ldb;
    double _rcond = rcond;
    int _lwork = lwork;
    dgesvx_(&_fact, &_trans, &_n, &_nrhs, a, &_lda, af, &_ldaf, ipiv, &_equed, r, c, b, &_ldb, x, ldx, &_rcond, ferr, berr, work, &_lwork, iwork, info);
}

/* dgges */
/* Forward declaration */
FBR_EXPORT void cblas_dgges(char* jobvsl, char* jobvsr, char sort, void* selctg, int n, double* a, int lda, double* b, int ldb, int* sdim, double* alphar, double* alphai, double beta, double* vsl, int* ldvsl, double* vsr, int* ldvsr, double* work, int lwork, int* bwork, int* info) {
    /* stub — underlying dgges not compiled */
    return;
}


/* dggglm */
FBR_EXPORT void cblas_dggglm(int n, int m, int p, double *a, int lda, double *b, int ldb,
                              double *d, double *x, double *y, double *work, int lwork, int *info) {
    (void)n; (void)m; (void)p; (void)a; (void)lda; (void)b; (void)ldb;
    (void)d; (void)x; (void)y; (void)work; (void)lwork;
    if (info) *info = -999; /* stub */
}


/* dgglse */
FBR_EXPORT void cblas_dgglse(int m, int n, int p, double *a, int lda, double *b, int ldb,
                              double *c, double *d, double *x, double *work, int lwork, int *info) {
    (void)m; (void)n; (void)p; (void)a; (void)lda; (void)b; (void)ldb;
    (void)c; (void)d; (void)x; (void)work; (void)lwork;
    if (info) *info = -999; /* stub */
}


/* dgtsvx */
/* Forward declaration */
extern void dgtsvx_(char *fact, char *trans, int *n, int *nrhs, double *dl, double *d, double *du, double *dlf, double *df, double *duf, double *du2, int *ipiv, double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info);
FBR_EXPORT void cblas_dgtsvx(char fact, char trans, int n, int nrhs, double *dl, double *d, double *du, double *dlf, double *df, double *duf, double *du2, int *ipiv, double *b, int ldb, double *x, int *ldx, double rcond, double *ferr, double *berr, double *work, int *iwork, int *info) {
    char _fact = fact;
    char _trans = trans;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    double _rcond = rcond;
    dgtsvx_(&_fact, &_trans, &_n, &_nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &_ldb, x, ldx, &_rcond, ferr, berr, work, iwork, info);
}

/* dhetd2 */
/* Forward declaration */
extern void dhetd2(void);
FBR_EXPORT void cblas_dhetd2(void) {
    dhetd2();
}

/* dhseqr */
/* Forward declaration */
FBR_EXPORT int cblas_dhseqr(char job, char compz, int n, int ilo, int ihi, double *h, int ldh, double *wr, double *wi, double *z, int ldz, double *work, int lwork, int *info) {
    /* stub — underlying dhseqr_ref not compiled */
    return -999;
}


/* dorglq */
/* Forward declaration */
FBR_EXPORT void cblas_dorglq(int m, int n, int k, double *a, int lda, double *tau, double *work, int lwork, int *info) {
    /* stub — underlying dorglq not compiled */
    if (info) *info = -999;
}


/* dpbsv — banded Cholesky solve, real double */
FBR_EXPORT void cblas_dpbsv(char uplo, int n, int kd, int nrhs, double *ab, int ldab, double *b, int ldb, int *info) {
    int rc = dpbtrf_ref(uplo, n, kd, ab, ldab);
    if (rc != 0) { if (info) *info = rc; return; }
    rc = dpbtrs_ref(uplo, n, kd, nrhs, ab, ldab, b, ldb);
    if (info) *info = rc;
}

/* dpbsvx */
/* Forward declaration */
FBR_EXPORT void cblas_dpbsvx(char fact, char uplo, int n, int kd, int nrhs, double* ab, int ldab, double* afb, int ldafb, char equed, double* s, double* b, int ldb, double* x, int* ldx, double rcond, double* ferr, double* berr, double* work, int* iwork, int* info) {
    /* stub — underlying dpbsvx not compiled */
    return;
}


/* dposv — Cholesky solve, real double */
FBR_EXPORT void cblas_dposv(char uplo, int n, int nrhs, double *a, int lda, double *b, int ldb, int *info) {
    int rc = dpotrf_ref(uplo, n, a, lda, &(int){0});
    if (rc != 0) { if (info) *info = rc; return; }
    rc = dpotrs_ref(uplo, n, a, lda, b, ldb, nrhs);
    if (info) *info = rc;
}

/* dposvx */
/* Forward declaration */
extern void dposvx_(char* fact, char* uplo, int* n, int* nrhs, double* a, int* lda, double* af, int* ldaf, char* equed, double* s, double* b, int* ldb, double* x, int* ldx, double* rcond, double* ferr, double* berr, double* work, int* iwork, int* info);
FBR_EXPORT void cblas_dposvx(char fact, char uplo, int n, int nrhs, double* a, int lda, double* af, int ldaf, char equed, double* s, double* b, int ldb, double* x, int* ldx, double rcond, double* ferr, double* berr, double* work, int* iwork, int* info) {
    char _fact = fact;
    char _uplo = uplo;
    int _n = n;
    int _nrhs = nrhs;
    int _lda = lda;
    int _ldaf = ldaf;
    char _equed = equed;
    int _ldb = ldb;
    double _rcond = rcond;
    dposvx_(&_fact, &_uplo, &_n, &_nrhs, a, &_lda, af, &_ldaf, &_equed, s, b, &_ldb, x, ldx, &_rcond, ferr, berr, work, iwork, info);
}

/* dposvxx */
/* Forward declaration */
FBR_EXPORT void cblas_dposvxx(int n, int *info) {
    /* stub — underlying dposvxx not compiled */
    if (info) *info = -999;
}


/* dppsv — packed Cholesky solve, real double */
FBR_EXPORT void cblas_dppsv(char uplo, int n, int nrhs, double *ap, double *b, int ldb, int *info) {
    int rc = dpptrf_ref(uplo, n, ap);
    if (rc != 0) { if (info) *info = rc; return; }
    rc = dpptrs_ref(uplo, n, nrhs, ap, b, ldb);
    if (info) *info = rc;
}

/* dppsvx */
/* Forward declaration */
FBR_EXPORT void cblas_dppsvx(char fact, char uplo, int n, int nrhs, double* ap, double* afp, char equed, double* s, double* b, int ldb, double* x, int* ldx, double rcond, double* ferr, double* berr, double* work, int* iwork, int* info) {
    /* stub — underlying dppsvx not compiled */
    return;
}


/* dptsv — tridiagonal SPD solve, real double */
FBR_EXPORT void cblas_dptsv(int n, int nrhs, double *d, double *e, double *b, int ldb, int *info) {
    int _info = 0;
    dpttrf_ref(n, d, e, &_info);
    if (_info != 0) { if (info) *info = _info; return; }
    dpttrs_ref(n, nrhs, d, e, b, ldb, &_info);
    if (info) *info = _info;
}

/* dptsvx */
/* Forward declaration */
extern void dptsvx(char *fact, int *n, int *nrhs, double *d, double *e, double *df, double *ef, double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *info);
FBR_EXPORT void cblas_dptsvx(char fact, int n, int nrhs, double *d, double *e, double *df, double *ef, double *b, int ldb, double *x, int *ldx, double rcond, double *ferr, double *berr, double *work, int *info) {
    char _fact = fact;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    double _rcond = rcond;
    dptsvx(&_fact, &_n, &_nrhs, d, e, df, ef, b, &_ldb, x, ldx, &_rcond, ferr, berr, work, info);
}

/* dsbev */
/* Forward declaration */
extern void dsbev(char *jobz, char *uplo, int *n, int *kd, double *ab, int *ldab, double *w, double *z, int *ldz, double *work, int *info);
FBR_EXPORT void cblas_dsbev(char jobz, char uplo, int n, int kd, double *ab, int ldab, double *w, double *z, int ldz, double *work, int *info) {
    char _jobz = jobz;
    char _uplo = uplo;
    int _n = n;
    int _kd = kd;
    int _ldab = ldab;
    int _ldz = ldz;
    dsbev(&_jobz, &_uplo, &_n, &_kd, ab, &_ldab, w, z, &_ldz, work, info);
}

/* dsbevd */
/* Forward declaration */
FBR_EXPORT void cblas_dsbevd(char jobz, char uplo, int n, int kd, double* ab, int ldab, double* w, double* z, int ldz, double* work, int lwork, int* iwork, int liwork, int* info) {
    /* stub — underlying dsbevd not compiled */
    return;
}


/* dsbevx */
/* Forward declaration */
FBR_EXPORT void cblas_dsbevx(char jobz, char range, char uplo, int n, int kd, double* ab, int ldab, double* q, int ldq, double* vl, double* vu, int il, int iu, double abstol, int m, double* w, double* z, int ldz, double* work, int* iwork, int* ifail, int* info) {
    /* stub — underlying dsbevx not compiled */
    return;
}


/* dsbgv */
/* Forward declaration */
extern void dsbgv(char *jobz, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb, int *ldbb, double *w, double *z, int *ldz, double *work, int *info);
FBR_EXPORT void cblas_dsbgv(char jobz, char uplo, int n, int *ka, int kb, double *ab, int ldab, double *bb, int *ldbb, double *w, double *z, int ldz, double *work, int *info) {
    char _jobz = jobz;
    char _uplo = uplo;
    int _n = n;
    int _kb = kb;
    int _ldab = ldab;
    int _ldz = ldz;
    dsbgv(&_jobz, &_uplo, &_n, ka, &_kb, ab, &_ldab, bb, ldbb, w, z, &_ldz, work, info);
}

/* dsbgvd */
/* Forward declaration */
extern void dsbgvd(char *jobz, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb, int *ldbb, double *w, double *z, int *ldz, double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void cblas_dsbgvd(char jobz, char uplo, int n, int *ka, int kb, double *ab, int ldab, double *bb, int *ldbb, double *w, double *z, int ldz, double *work, int lwork, int *iwork, int liwork, int *info) {
    char _jobz = jobz;
    char _uplo = uplo;
    int _n = n;
    int _kb = kb;
    int _ldab = ldab;
    int _ldz = ldz;
    int _lwork = lwork;
    int _liwork = liwork;
    dsbgvd(&_jobz, &_uplo, &_n, ka, &_kb, ab, &_ldab, bb, ldbb, w, z, &_ldz, work, &_lwork, iwork, &_liwork, info);
}

/* dsbgvx */
/* Forward declaration */
extern void dsbgvx(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb, int *ldbb, double *q, int *ldq, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double *z, int *ldz, double *work, int *iwork, int *ifail, int *info);
FBR_EXPORT void cblas_dsbgvx(char jobz, char range, char uplo, int n, int *ka, int kb, double *ab, int ldab, double *bb, int *ldbb, double *q, int ldq, double *vl, double *vu, int il, int iu, double abstol, int m, double *w, double *z, int ldz, double *work, int *iwork, int *ifail, int *info) {
    char _jobz = jobz;
    char _range = range;
    char _uplo = uplo;
    int _n = n;
    int _kb = kb;
    int _ldab = ldab;
    int _ldq = ldq;
    int _il = il;
    int _iu = iu;
    double _abstol = abstol;
    int _m = m;
    int _ldz = ldz;
    dsbgvx(&_jobz, &_range, &_uplo, &_n, ka, &_kb, ab, &_ldab, bb, ldbb, q, &_ldq, vl, vu, &_il, &_iu, &_abstol, &_m, w, z, &_ldz, work, iwork, ifail, info);
}

/* dspev */
/* Forward declaration */
extern void dspev(char *jobz, char *uplo, int *n, double *ap, double *w, double *z, int *ldz, double *work, int *info);
FBR_EXPORT void cblas_dspev(char jobz, char uplo, int n, double *ap, double *w, double *z, int ldz, double *work, int *info) {
    char _jobz = jobz;
    char _uplo = uplo;
    int _n = n;
    int _ldz = ldz;
    dspev(&_jobz, &_uplo, &_n, ap, w, z, &_ldz, work, info);
}

/* dspevd */
/* Forward declaration */
extern void dspevd(char *jobz, char *uplo, int *n, double *ap, double *w, double *z, int *ldz, double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void cblas_dspevd(char jobz, char uplo, int n, double *ap, double *w, double *z, int ldz, double *work, int lwork, int *iwork, int liwork, int *info) {
    char _jobz = jobz;
    char _uplo = uplo;
    int _n = n;
    int _ldz = ldz;
    int _lwork = lwork;
    int _liwork = liwork;
    dspevd(&_jobz, &_uplo, &_n, ap, w, z, &_ldz, work, &_lwork, iwork, &_liwork, info);
}

/* dspevx */
/* Forward declaration */
extern void dspevx(char *jobz, char *range, char *uplo, int *n, double *ap, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double *z, int *ldz, double *work, int *iwork, int *ifail, int *info);
FBR_EXPORT void cblas_dspevx(char jobz, char range, char uplo, int n, double *ap, double *vl, double *vu, int il, int iu, double abstol, int m, double *w, double *z, int ldz, double *work, int *iwork, int *ifail, int *info) {
    char _jobz = jobz;
    char _range = range;
    char _uplo = uplo;
    int _n = n;
    int _il = il;
    int _iu = iu;
    double _abstol = abstol;
    int _m = m;
    int _ldz = ldz;
    dspevx(&_jobz, &_range, &_uplo, &_n, ap, vl, vu, &_il, &_iu, &_abstol, &_m, w, z, &_ldz, work, iwork, ifail, info);
}

/* dspgv */
/* Forward declaration */
extern void dspgv(int *itype, char *jobz, char *uplo, int *n, double *ap, double *bp, double *w, double *z, int *ldz, double *work, int *info);
FBR_EXPORT void cblas_dspgv(int *itype, char jobz, char uplo, int n, double *ap, double *bp, double *w, double *z, int ldz, double *work, int *info) {
    char _jobz = jobz;
    char _uplo = uplo;
    int _n = n;
    int _ldz = ldz;
    dspgv(itype, &_jobz, &_uplo, &_n, ap, bp, w, z, &_ldz, work, info);
}

/* dspgvd */
/* Forward declaration */
extern void dspgvd(int *itype, char *jobz, char *uplo, int *n, double *ap, double *bp, double *w, double *z, int *ldz, double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void cblas_dspgvd(int *itype, char jobz, char uplo, int n, double *ap, double *bp, double *w, double *z, int ldz, double *work, int lwork, int *iwork, int liwork, int *info) {
    char _jobz = jobz;
    char _uplo = uplo;
    int _n = n;
    int _ldz = ldz;
    int _lwork = lwork;
    int _liwork = liwork;
    dspgvd(itype, &_jobz, &_uplo, &_n, ap, bp, w, z, &_ldz, work, &_lwork, iwork, &_liwork, info);
}

/* dspgvx */
/* Forward declaration */
extern void dspgvx(int *itype, char *jobz, char *range, char *uplo, int *n, double *ap, double *bp, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double *z, int *ldz, double *work, int *iwork, int *ifail, int *info);
FBR_EXPORT void cblas_dspgvx(int *itype, char jobz, char range, char uplo, int n, double *ap, double *bp, double *vl, double *vu, int il, int iu, double abstol, int m, double *w, double *z, int ldz, double *work, int *iwork, int *ifail, int *info) {
    char _jobz = jobz;
    char _range = range;
    char _uplo = uplo;
    int _n = n;
    int _il = il;
    int _iu = iu;
    double _abstol = abstol;
    int _m = m;
    int _ldz = ldz;
    dspgvx(itype, &_jobz, &_range, &_uplo, &_n, ap, bp, vl, vu, &_il, &_iu, &_abstol, &_m, w, z, &_ldz, work, iwork, ifail, info);
}

/* dspsv */
/* Forward declaration */
extern void dspsv(char *uplo, int *n, int *nrhs, double *ap, int *ipiv, double *b, int *ldb, int *info);
FBR_EXPORT void cblas_dspsv(char uplo, int n, int nrhs, double *ap, int *ipiv, double *b, int ldb, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    dspsv(&_uplo, &_n, &_nrhs, ap, ipiv, b, &_ldb, info);
}

/* dspsvx */
/* Forward declaration */
extern void dspsvx(char *fact, char *uplo, int *n, int *nrhs, double *ap, double *afp, int *ipiv, double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info);
FBR_EXPORT void cblas_dspsvx(char fact, char uplo, int n, int nrhs, double *ap, double *afp, int *ipiv, double *b, int ldb, double *x, int *ldx, double rcond, double *ferr, double *berr, double *work, int *iwork, int *info) {
    char _fact = fact;
    char _uplo = uplo;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    double _rcond = rcond;
    dspsvx(&_fact, &_uplo, &_n, &_nrhs, ap, afp, ipiv, b, &_ldb, x, ldx, &_rcond, ferr, berr, work, iwork, info);
}

/* dsptri */
/* Forward declaration */
extern void dsptri_(char *uplo, int *n, double *ap, const int *ipiv, double *work, int *info);
FBR_EXPORT void cblas_dsptri(char uplo, int n, double *ap, const int *ipiv, double *work, int *info) {
    char _uplo = uplo;
    int _n = n;
    dsptri_(&_uplo, &_n, ap, ipiv, work, info);
}

/* dstev */
/* Forward declaration */
extern void dstev_(char *jobz, int *n, double *d, double *e, double *z, int *ldz, double *work, int *info);
FBR_EXPORT void cblas_dstev(char jobz, int n, double *d, double *e, double *z, int ldz, double *work, int *info) {
    char _jobz = jobz;
    int _n = n;
    int _ldz = ldz;
    dstev_(&_jobz, &_n, d, e, z, &_ldz, work, info);
}

/* dsyevr */
/* Forward declaration */
FBR_EXPORT void cblas_dsyevr(char jobz, char range, char uplo, int n, double *a, int lda, double *vl, double *vu, int il, int iu, double abstol, int m, double *w, double *z, int ldz, int *isuppz, double *work, int lwork, int *iwork, int liwork, int *info) {
    /* stub — underlying dsyevr not compiled */
    if (info) *info = -999;
}


/* dsysvx */
/* Forward declaration */
FBR_EXPORT void cblas_dsysvx(char fact, char uplo, int n, int nrhs, double *a, int lda, double *af, int ldaf, int *ipiv, double *b, int ldb, double *x, int *ldx, double rcond, double *ferr, double *berr, double *work, int lwork, int *iwork, int *info) {
    /* stub — underlying dsysvx not compiled */
    if (info) *info = -999;
}


/* dsysvxx */
/* Forward declaration */
FBR_EXPORT void cblas_dsysvxx(int n, int *info) {
    /* stub — underlying dsysvxx not compiled */
    if (info) *info = -999;
}


/* dtrevc */
/* Forward declaration */
FBR_EXPORT int cblas_dtrevc(char side, char howmny, int *select, int n, double *t, int ldt, double *vl, int ldvl, double *vr, int ldvr, int mm, int *m, double *work, int *info) {
    /* stub — underlying dtrevc_ref not compiled */
    return -999;
}


/* sgbcon */
/* cblas_sgbcon — now implemented in lapack_decomposition_cblas_wrappers.c */

/* sgbrfs */
/* Forward declaration */
extern void sgbrfs_(char *trans, int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb, int *ipiv, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
FBR_EXPORT void cblas_sgbrfs(char trans, int n, int kl, int ku, int nrhs, float *ab, int ldab, float *afb, int ldafb, int *ipiv, float *b, int ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info) {
    char _trans = trans;
    int _n = n;
    int _kl = kl;
    int _ku = ku;
    int _nrhs = nrhs;
    int _ldab = ldab;
    int _ldafb = ldafb;
    int _ldb = ldb;
    sgbrfs_(&_trans, &_n, &_kl, &_ku, &_nrhs, ab, &_ldab, afb, &_ldafb, ipiv, b, &_ldb, x, ldx, ferr, berr, work, iwork, info);
}

/* sgbsv */
/* Forward declaration */
extern void sgbsv_(int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab, int *ipiv, float *b, int *ldb, int *info);
FBR_EXPORT void cblas_sgbsv(int n, int kl, int ku, int nrhs, float *ab, int ldab, int *ipiv, float *b, int ldb, int *info) {
    int _n = n;
    int _kl = kl;
    int _ku = ku;
    int _nrhs = nrhs;
    int _ldab = ldab;
    int _ldb = ldb;
    sgbsv_(&_n, &_kl, &_ku, &_nrhs, ab, &_ldab, ipiv, b, &_ldb, info);
}

/* sgbsvx */
/* Forward declaration */
extern void sgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb, int *ipiv, char *equed, float *r_vec, float *c_vec, float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);
FBR_EXPORT void cblas_sgbsvx(char fact, char trans, int n, int kl, int ku, int nrhs, float *ab, int ldab, float *afb, int ldafb, int *ipiv, char equed, float *r_vec, float *c_vec, float *b, int ldb, float *x, int *ldx, float rcond, float *ferr, float *berr, float *work, int *iwork, int *info) {
    char _fact = fact;
    char _trans = trans;
    int _n = n;
    int _kl = kl;
    int _ku = ku;
    int _nrhs = nrhs;
    int _ldab = ldab;
    int _ldafb = ldafb;
    char _equed = equed;
    int _ldb = ldb;
    float _rcond = rcond;
    sgbsvx_(&_fact, &_trans, &_n, &_kl, &_ku, &_nrhs, ab, &_ldab, afb, &_ldafb, ipiv, &_equed, r_vec, c_vec, b, &_ldb, x, ldx, &_rcond, ferr, berr, work, iwork, info);
}

/* sgbtrf */
/* Forward declaration */
extern void sgbtrf_(int *m, int *n, int *kl, int *ku, float *ab, int *ldab, int *ipiv, int *info);
FBR_EXPORT void cblas_sgbtrf(int m, int n, int kl, int ku, float *ab, int ldab, int *ipiv, int *info) {
    int _m = m;
    int _n = n;
    int _kl = kl;
    int _ku = ku;
    int _ldab = ldab;
    sgbtrf_(&_m, &_n, &_kl, &_ku, ab, &_ldab, ipiv, info);
}

/* sgbtrs */
/* Forward declaration */
extern void sgbtrs_(char *trans, int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab, int *ipiv, float *b, int *ldb, int *info);
FBR_EXPORT void cblas_sgbtrs(char trans, int n, int kl, int ku, int nrhs, float *ab, int ldab, int *ipiv, float *b, int ldb, int *info) {
    char _trans = trans;
    int _n = n;
    int _kl = kl;
    int _ku = ku;
    int _nrhs = nrhs;
    int _ldab = ldab;
    int _ldb = ldb;
    sgbtrs_(&_trans, &_n, &_kl, &_ku, &_nrhs, ab, &_ldab, ipiv, b, &_ldb, info);
}

/* sgelsd */
FBR_EXPORT void cblas_sgelsd(int m, int n, int nrhs, float *a, int lda, float *b, int ldb,
                              float *s, float rcond, int *rank, float *work, int lwork, int *iwork, int *info) {
    (void)m; (void)n; (void)nrhs; (void)a; (void)lda; (void)b; (void)ldb;
    (void)s; (void)rcond; (void)rank; (void)work; (void)lwork; (void)iwork;
    if (info) *info = -999; /* stub */
}


/* sgerfs */
/* Forward declaration */
extern void sgerfs_(char *trans, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
FBR_EXPORT void cblas_sgerfs(char trans, int n, int nrhs, float *a, int lda, float *af, int ldaf, int *ipiv, float *b, int ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info) {
    char _trans = trans;
    int _n = n;
    int _nrhs = nrhs;
    int _lda = lda;
    int _ldaf = ldaf;
    int _ldb = ldb;
    sgerfs_(&_trans, &_n, &_nrhs, a, &_lda, af, &_ldaf, ipiv, b, &_ldb, x, ldx, ferr, berr, work, iwork, info);
}

/* sgesvx */
/* Forward declaration */
extern void sgesvx_(char *fact, char *trans, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv, char *equed, float *r, float *c, float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *info);
FBR_EXPORT void cblas_sgesvx(char fact, char trans, int n, int nrhs, float *a, int lda, float *af, int ldaf, int *ipiv, char equed, float *r, float *c, float *b, int ldb, float *x, int *ldx, float rcond, float *ferr, float *berr, float *work, int lwork, int *iwork, int *info) {
    char _fact = fact;
    char _trans = trans;
    int _n = n;
    int _nrhs = nrhs;
    int _lda = lda;
    int _ldaf = ldaf;
    char _equed = equed;
    int _ldb = ldb;
    float _rcond = rcond;
    int _lwork = lwork;
    sgesvx_(&_fact, &_trans, &_n, &_nrhs, a, &_lda, af, &_ldaf, ipiv, &_equed, r, c, b, &_ldb, x, ldx, &_rcond, ferr, berr, work, &_lwork, iwork, info);
}

/* sgges */
/* Forward declaration */
FBR_EXPORT void cblas_sgges(char* jobvsl, char* jobvsr, char sort, void* selctg, int n, float* a, int lda, float* b, int ldb, int* sdim, float* alphar, float* alphai, float beta, float* vsl, int* ldvsl, float* vsr, int* ldvsr, float* work, int lwork, int* bwork, int* info) {
    /* stub — underlying sgges not compiled */
    return;
}


/* sggglm */
FBR_EXPORT void cblas_sggglm(int n, int m, int p, float *a, int lda, float *b, int ldb,
                              float *d, float *x, float *y, float *work, int lwork, int *info) {
    (void)n; (void)m; (void)p; (void)a; (void)lda; (void)b; (void)ldb;
    (void)d; (void)x; (void)y; (void)work; (void)lwork;
    if (info) *info = -999; /* stub */
}


/* sgglse */
FBR_EXPORT void cblas_sgglse(int m, int n, int p, float *a, int lda, float *b, int ldb,
                              float *c, float *d, float *x, float *work, int lwork, int *info) {
    (void)m; (void)n; (void)p; (void)a; (void)lda; (void)b; (void)ldb;
    (void)c; (void)d; (void)x; (void)work; (void)lwork;
    if (info) *info = -999; /* stub */
}


/* sgtsvx */
/* Forward declaration */
extern void sgtsvx_(char *fact, char *trans, int *n, int *nrhs, float *dl, float *d, float *du, float *dlf, float *df, float *duf, float *du2, int *ipiv, float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);
FBR_EXPORT void cblas_sgtsvx(char fact, char trans, int n, int nrhs, float *dl, float *d, float *du, float *dlf, float *df, float *duf, float *du2, int *ipiv, float *b, int ldb, float *x, int *ldx, float rcond, float *ferr, float *berr, float *work, int *iwork, int *info) {
    char _fact = fact;
    char _trans = trans;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    float _rcond = rcond;
    sgtsvx_(&_fact, &_trans, &_n, &_nrhs, dl, d, du, dlf, df, duf, du2, ipiv, b, &_ldb, x, ldx, &_rcond, ferr, berr, work, iwork, info);
}

/* shetd2 */
/* Forward declaration */
extern void shetd2(void);
FBR_EXPORT void cblas_shetd2(void) {
    shetd2();
}

/* shseqr */
/* Forward declaration */
FBR_EXPORT int cblas_shseqr(char job, char compz, int n, int ilo, int ihi, float *h, int ldh, float *wr, float *wi, float *z, int ldz, float *work, int lwork, int *info) {
    /* stub — underlying shseqr_ref not compiled */
    return -999;
}


/* sorglq */
/* Forward declaration */
FBR_EXPORT void cblas_sorglq(int m, int n, int k, float *a, int lda, float *tau, float *work, int lwork, int *info) {
    /* stub — underlying sorglq not compiled */
    if (info) *info = -999;
}


/* spbsv — banded Cholesky solve, real float */
FBR_EXPORT void cblas_spbsv(char uplo, int n, int kd, int nrhs, float *ab, int ldab, float *b, int ldb, int *info) {
    int rc = spbtrf_ref(uplo, n, kd, ab, ldab);
    if (rc != 0) { if (info) *info = rc; return; }
    rc = spbtrs_ref(uplo, n, kd, nrhs, ab, ldab, b, ldb);
    if (info) *info = rc;
}

/* spbsvx */
/* Forward declaration */
FBR_EXPORT void cblas_spbsvx(char fact, char uplo, int n, int kd, int nrhs, float* ab, int ldab, float* afb, int ldafb, char equed, float* s, float* b, int ldb, float* x, int* ldx, float rcond, float* ferr, float* berr, float* work, int* iwork, int* info) {
    /* stub — underlying spbsvx not compiled */
    return;
}


/* sposv */
/* Forward declaration */
extern void sposv(char *uplo, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, int *info);
/* sposv — Cholesky solve, real float */
FBR_EXPORT void cblas_sposv(char uplo, int n, int nrhs, float *a, int lda, float *b, int ldb, int *info) {
    int rc = spotrf_ref(uplo, n, a, lda, &(int){0});
    if (rc != 0) { if (info) *info = rc; return; }
    rc = spotrs_ref(uplo, n, a, lda, b, ldb, nrhs);
    if (info) *info = rc;
}

/* sposvx */
/* Forward declaration */
extern void sposvx_(char* fact, char* uplo, int* n, int* nrhs, float* a, int* lda, float* af, int* ldaf, char* equed, float* s, float* b, int* ldb, float* x, int* ldx, float* rcond, float* ferr, float* berr, float* work, int* iwork, int* info);
FBR_EXPORT void cblas_sposvx(char fact, char uplo, int n, int nrhs, float* a, int lda, float* af, int ldaf, char equed, float* s, float* b, int ldb, float* x, int* ldx, float rcond, float* ferr, float* berr, float* work, int* iwork, int* info) {
    char _fact = fact;
    char _uplo = uplo;
    int _n = n;
    int _nrhs = nrhs;
    int _lda = lda;
    int _ldaf = ldaf;
    char _equed = equed;
    int _ldb = ldb;
    float _rcond = rcond;
    sposvx_(&_fact, &_uplo, &_n, &_nrhs, a, &_lda, af, &_ldaf, &_equed, s, b, &_ldb, x, ldx, &_rcond, ferr, berr, work, iwork, info);
}

/* sposvxx */
/* Forward declaration */
FBR_EXPORT void cblas_sposvxx(int n, int *info) {
    /* stub — underlying sposvxx not compiled */
    if (info) *info = -999;
}


/* sppsv — packed Cholesky solve, real float */
FBR_EXPORT void cblas_sppsv(char uplo, int n, int nrhs, float *ap, float *b, int ldb, int *info) {
    int rc = spptrf_ref(uplo, n, ap);
    if (rc != 0) { if (info) *info = rc; return; }
    rc = spptrs_ref(uplo, n, nrhs, ap, b, ldb);
    if (info) *info = rc;
}

/* sppsvx */
/* Forward declaration */
FBR_EXPORT void cblas_sppsvx(char fact, char uplo, int n, int nrhs, float* ap, float* afp, char equed, float* s, float* b, int ldb, float* x, int* ldx, float rcond, float* ferr, float* berr, float* work, int* iwork, int* info) {
    /* stub — underlying sppsvx not compiled */
    return;
}


/* sptsv — tridiagonal SPD solve, real float */
FBR_EXPORT void cblas_sptsv(int n, int nrhs, float *d, float *e, float *b, int ldb, int *info) {
    int _info = 0;
    spttrf_ref(n, d, e, &_info);
    if (_info != 0) { if (info) *info = _info; return; }
    spttrs_ref(n, nrhs, d, e, b, ldb, &_info);
    if (info) *info = _info;
}

/* sptsvx */
/* Forward declaration */
extern void sptsvx(char *fact, int *n, int *nrhs, float *d, float *e, float *df, float *ef, float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work, int *info);
FBR_EXPORT void cblas_sptsvx(char fact, int n, int nrhs, float *d, float *e, float *df, float *ef, float *b, int ldb, float *x, int *ldx, float rcond, float *ferr, float *berr, float *work, int *info) {
    char _fact = fact;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    float _rcond = rcond;
    sptsvx(&_fact, &_n, &_nrhs, d, e, df, ef, b, &_ldb, x, ldx, &_rcond, ferr, berr, work, info);
}

/* ssbev */
/* Forward declaration */
extern void ssbev(char *jobz, char *uplo, int *n, int *kd, float *ab, int *ldab, float *w, float *z, int *ldz, float *work, int *info);
FBR_EXPORT void cblas_ssbev(char jobz, char uplo, int n, int kd, float *ab, int ldab, float *w, float *z, int ldz, float *work, int *info) {
    char _jobz = jobz;
    char _uplo = uplo;
    int _n = n;
    int _kd = kd;
    int _ldab = ldab;
    int _ldz = ldz;
    ssbev(&_jobz, &_uplo, &_n, &_kd, ab, &_ldab, w, z, &_ldz, work, info);
}

/* ssbevd */
/* Forward declaration */
FBR_EXPORT void cblas_ssbevd(char jobz, char uplo, int n, int kd, float* ab, int ldab, float* w, float* z, int ldz, float* work, int lwork, int* iwork, int liwork, int* info) {
    /* stub — underlying ssbevd not compiled */
    return;
}


/* ssbevx */
/* Forward declaration */
FBR_EXPORT void cblas_ssbevx(char jobz, char range, char uplo, int n, int kd, float* ab, int ldab, float* q, int ldq, float* vl, float* vu, int il, int iu, float abstol, int m, float* w, float* z, int ldz, float* work, int* iwork, int* ifail, int* info) {
    /* stub — underlying ssbevx not compiled */
    return;
}


/* ssbgv */
/* Forward declaration */
extern void ssbgv(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb, float *w, float *z, int *ldz, float *work, int *info);
FBR_EXPORT void cblas_ssbgv(char jobz, char uplo, int n, int *ka, int kb, float *ab, int ldab, float *bb, int *ldbb, float *w, float *z, int ldz, float *work, int *info) {
    char _jobz = jobz;
    char _uplo = uplo;
    int _n = n;
    int _kb = kb;
    int _ldab = ldab;
    int _ldz = ldz;
    ssbgv(&_jobz, &_uplo, &_n, ka, &_kb, ab, &_ldab, bb, ldbb, w, z, &_ldz, work, info);
}

/* ssbgvd */
/* Forward declaration */
extern void ssbgvd(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb, float *w, float *z, int *ldz, float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void cblas_ssbgvd(char jobz, char uplo, int n, int *ka, int kb, float *ab, int ldab, float *bb, int *ldbb, float *w, float *z, int ldz, float *work, int lwork, int *iwork, int liwork, int *info) {
    char _jobz = jobz;
    char _uplo = uplo;
    int _n = n;
    int _kb = kb;
    int _ldab = ldab;
    int _ldz = ldz;
    int _lwork = lwork;
    int _liwork = liwork;
    ssbgvd(&_jobz, &_uplo, &_n, ka, &_kb, ab, &_ldab, bb, ldbb, w, z, &_ldz, work, &_lwork, iwork, &_liwork, info);
}

/* ssbgvx */
/* Forward declaration */
extern void ssbgvx(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb, float *q, int *ldq, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z, int *ldz, float *work, int *iwork, int *ifail, int *info);
FBR_EXPORT void cblas_ssbgvx(char jobz, char range, char uplo, int n, int *ka, int kb, float *ab, int ldab, float *bb, int *ldbb, float *q, int ldq, float *vl, float *vu, int il, int iu, float abstol, int m, float *w, float *z, int ldz, float *work, int *iwork, int *ifail, int *info) {
    char _jobz = jobz;
    char _range = range;
    char _uplo = uplo;
    int _n = n;
    int _kb = kb;
    int _ldab = ldab;
    int _ldq = ldq;
    int _il = il;
    int _iu = iu;
    float _abstol = abstol;
    int _m = m;
    int _ldz = ldz;
    ssbgvx(&_jobz, &_range, &_uplo, &_n, ka, &_kb, ab, &_ldab, bb, ldbb, q, &_ldq, vl, vu, &_il, &_iu, &_abstol, &_m, w, z, &_ldz, work, iwork, ifail, info);
}

/* sspev */
/* Forward declaration */
extern void sspev(char *jobz, char *uplo, int *n, float *ap, float *w, float *z, int *ldz, float *work, int *info);
FBR_EXPORT void cblas_sspev(char jobz, char uplo, int n, float *ap, float *w, float *z, int ldz, float *work, int *info) {
    char _jobz = jobz;
    char _uplo = uplo;
    int _n = n;
    int _ldz = ldz;
    sspev(&_jobz, &_uplo, &_n, ap, w, z, &_ldz, work, info);
}

/* sspevd */
/* Forward declaration */
extern void sspevd(char *jobz, char *uplo, int *n, float *ap, float *w, float *z, int *ldz, float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void cblas_sspevd(char jobz, char uplo, int n, float *ap, float *w, float *z, int ldz, float *work, int lwork, int *iwork, int liwork, int *info) {
    char _jobz = jobz;
    char _uplo = uplo;
    int _n = n;
    int _ldz = ldz;
    int _lwork = lwork;
    int _liwork = liwork;
    sspevd(&_jobz, &_uplo, &_n, ap, w, z, &_ldz, work, &_lwork, iwork, &_liwork, info);
}

/* sspevx */
/* Forward declaration */
extern void sspevx(char *jobz, char *range, char *uplo, int *n, float *ap, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z, int *ldz, float *work, int *iwork, int *ifail, int *info);
FBR_EXPORT void cblas_sspevx(char jobz, char range, char uplo, int n, float *ap, float *vl, float *vu, int il, int iu, float abstol, int m, float *w, float *z, int ldz, float *work, int *iwork, int *ifail, int *info) {
    char _jobz = jobz;
    char _range = range;
    char _uplo = uplo;
    int _n = n;
    int _il = il;
    int _iu = iu;
    float _abstol = abstol;
    int _m = m;
    int _ldz = ldz;
    sspevx(&_jobz, &_range, &_uplo, &_n, ap, vl, vu, &_il, &_iu, &_abstol, &_m, w, z, &_ldz, work, iwork, ifail, info);
}

/* sspgv */
/* Forward declaration */
extern void sspgv(int *itype, char *jobz, char *uplo, int *n, float *ap, float *bp, float *w, float *z, int *ldz, float *work, int *info);
FBR_EXPORT void cblas_sspgv(int *itype, char jobz, char uplo, int n, float *ap, float *bp, float *w, float *z, int ldz, float *work, int *info) {
    char _jobz = jobz;
    char _uplo = uplo;
    int _n = n;
    int _ldz = ldz;
    sspgv(itype, &_jobz, &_uplo, &_n, ap, bp, w, z, &_ldz, work, info);
}

/* sspgvd */
/* Forward declaration */
extern void sspgvd(int *itype, char *jobz, char *uplo, int *n, float *ap, float *bp, float *w, float *z, int *ldz, float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void cblas_sspgvd(int *itype, char jobz, char uplo, int n, float *ap, float *bp, float *w, float *z, int ldz, float *work, int lwork, int *iwork, int liwork, int *info) {
    char _jobz = jobz;
    char _uplo = uplo;
    int _n = n;
    int _ldz = ldz;
    int _lwork = lwork;
    int _liwork = liwork;
    sspgvd(itype, &_jobz, &_uplo, &_n, ap, bp, w, z, &_ldz, work, &_lwork, iwork, &_liwork, info);
}

/* sspgvx */
/* Forward declaration */
extern void sspgvx(int *itype, char *jobz, char *range, char *uplo, int *n, float *ap, float *bp, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z, int *ldz, float *work, int *iwork, int *ifail, int *info);
FBR_EXPORT void cblas_sspgvx(int *itype, char jobz, char range, char uplo, int n, float *ap, float *bp, float *vl, float *vu, int il, int iu, float abstol, int m, float *w, float *z, int ldz, float *work, int *iwork, int *ifail, int *info) {
    char _jobz = jobz;
    char _range = range;
    char _uplo = uplo;
    int _n = n;
    int _il = il;
    int _iu = iu;
    float _abstol = abstol;
    int _m = m;
    int _ldz = ldz;
    sspgvx(itype, &_jobz, &_range, &_uplo, &_n, ap, bp, vl, vu, &_il, &_iu, &_abstol, &_m, w, z, &_ldz, work, iwork, ifail, info);
}

/* sspsv */
/* Forward declaration */
extern void sspsv(char *uplo, int *n, int *nrhs, float *ap, int *ipiv, float *b, int *ldb, int *info);
FBR_EXPORT void cblas_sspsv(char uplo, int n, int nrhs, float *ap, int *ipiv, float *b, int ldb, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    sspsv(&_uplo, &_n, &_nrhs, ap, ipiv, b, &_ldb, info);
}

/* sspsvx */
/* Forward declaration */
extern void sspsvx(char *fact, char *uplo, int *n, int *nrhs, float *ap, float *afp, int *ipiv, float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);
FBR_EXPORT void cblas_sspsvx(char fact, char uplo, int n, int nrhs, float *ap, float *afp, int *ipiv, float *b, int ldb, float *x, int *ldx, float rcond, float *ferr, float *berr, float *work, int *iwork, int *info) {
    char _fact = fact;
    char _uplo = uplo;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    float _rcond = rcond;
    sspsvx(&_fact, &_uplo, &_n, &_nrhs, ap, afp, ipiv, b, &_ldb, x, ldx, &_rcond, ferr, berr, work, iwork, info);
}

/* ssptri */
/* Forward declaration */
extern void ssptri_(char *uplo, int *n, float *ap, const int *ipiv, float *work, int *info);
FBR_EXPORT void cblas_ssptri(char uplo, int n, float *ap, const int *ipiv, float *work, int *info) {
    char _uplo = uplo;
    int _n = n;
    ssptri_(&_uplo, &_n, ap, ipiv, work, info);
}

/* sstev */
/* Forward declaration */
extern void sstev_(char *jobz, int *n, float *d, float *e, float *z, int *ldz, float *work, int *info);
FBR_EXPORT void cblas_sstev(char jobz, int n, float *d, float *e, float *z, int ldz, float *work, int *info) {
    char _jobz = jobz;
    int _n = n;
    int _ldz = ldz;
    sstev_(&_jobz, &_n, d, e, z, &_ldz, work, info);
}

/* ssyevr */
/* Forward declaration */
FBR_EXPORT void cblas_ssyevr(char jobz, char range, char uplo, int n, float *a, int lda, float *vl, float *vu, int il, int iu, float abstol, int m, float *w, float *z, int ldz, int *isuppz, float *work, int lwork, int *iwork, int liwork, int *info) {
    /* stub — underlying ssyevr not compiled */
    if (info) *info = -999;
}


/* ssysvx */
/* Forward declaration */
FBR_EXPORT void cblas_ssysvx(char fact, char uplo, int n, int nrhs, float *a, int lda, float *af, int ldaf, int *ipiv, float *b, int ldb, float *x, int *ldx, float rcond, float *ferr, float *berr, float *work, int lwork, int *iwork, int *info) {
    /* stub — underlying ssysvx not compiled */
    if (info) *info = -999;
}


/* ssysvxx */
/* Forward declaration */
FBR_EXPORT void cblas_ssysvxx(int n, int *info) {
    /* stub — underlying ssysvxx not compiled */
    if (info) *info = -999;
}


/* strevc */
/* Forward declaration */
FBR_EXPORT int cblas_strevc(char side, char howmny, int *select, int n, float *t, int ldt, float *vl, int ldvl, float *vr, int ldvr, int mm, int *m, float *work, int *info) {
    /* stub — underlying strevc_ref not compiled */
    return -999;
}


/* zbdsdc */
/* Forward declaration */
extern void zbdsdc(void);
FBR_EXPORT void cblas_zbdsdc(void) {
    zbdsdc();
}

/* zgbsv */
/* Forward declaration */
extern void zgbsv_(int *n, int *kl, int *ku, int *nrhs,
                   double _Complex *ab, int *ldab, int *ipiv,
                   double _Complex *b, int *ldb, int *info);
FBR_EXPORT void cblas_zgbsv(int n, int kl, int ku, int nrhs,
                             double _Complex *ab, int ldab, int *ipiv,
                             double _Complex *b, int ldb, int *info) {
    int _n = n;
    int _kl = kl;
    int _ku = ku;
    int _nrhs = nrhs;
    int _ldab = ldab;
    int _ldb = ldb;
    zgbsv_(&_n, &_kl, &_ku, &_nrhs, ab, &_ldab, ipiv, b, &_ldb, info);
}

/* zgbsvx */
/* Forward declaration */
FBR_EXPORT void cblas_zgbsvx(char fact, char trans, int n, int kl, int ku, int nrhs, double _Complex *ab, int ldab, double _Complex *afb, int ldafb, int *ipiv, char equed, double *r_vec, double *c_vec, double _Complex *b, int ldb, double _Complex *x, int *ldx, double rcond, double *ferr, double *berr, double _Complex *work, double *rwork, int *iwork, int *info) {
    /* stub — underlying zgbsvx not compiled */
    if (info) *info = -999;
}


/* zgbtrf */
/* Forward declaration */
extern void zgbtrf_(int *m, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, int *ipiv, int *info);
FBR_EXPORT void cblas_zgbtrf(int m, int n, int kl, int ku, double _Complex *ab, int ldab, int *ipiv, int *info) {
    int _m = m;
    int _n = n;
    int _kl = kl;
    int _ku = ku;
    int _ldab = ldab;
    zgbtrf_(&_m, &_n, &_kl, &_ku, ab, &_ldab, ipiv, info);
}

/* zgeesx */
/* Forward declaration */
FBR_EXPORT void cblas_zgeesx(char* jobvs, char sort, void* select, char sense, int n, double _Complex* a, int lda, int* sdim, double _Complex* w, double _Complex* vs, int ldvs, double* rconde, double* rcondv, double _Complex* work, int lwork, double* rwork, int* bwork, int* info) {
    /* stub — underlying zgeesx not compiled */
    return;
}


/* zgelsd */
FBR_EXPORT void cblas_zgelsd(int m, int n, int nrhs, double _Complex *a, int lda, double _Complex *b, int ldb,
                              double *s, double rcond, int *rank, double _Complex *work, int lwork,
                              double *rwork, int *iwork, int *info) {
    (void)m; (void)n; (void)nrhs; (void)a; (void)lda; (void)b; (void)ldb;
    (void)s; (void)rcond; (void)rank; (void)work; (void)lwork; (void)rwork; (void)iwork;
    if (info) *info = -999; /* stub */
}


/* zgesvxx */
/* Forward declaration */
FBR_EXPORT void cblas_zgesvxx(int n, int *info) {
    /* stub — underlying zgesvxx not compiled */
    if (info) *info = -999;
}


/* zgges */
/* Forward declaration */
FBR_EXPORT void cblas_zgges(char* jobvsl, char* jobvsr, char sort, void* selctg, int n, double _Complex* a, int lda, double _Complex* b, int ldb, int* sdim, double _Complex* alpha, double _Complex* beta, double _Complex* vsl, int* ldvsl, double _Complex* vsr, int* ldvsr, double _Complex* work, int lwork, double* rwork, int* bwork, int* info) {
    /* stub — underlying zgges not compiled */
    return;
}


/* zggesx */
/* Forward declaration */
FBR_EXPORT void cblas_zggesx(char* jobvsl, char* jobvsr, char sort, void* selctg, char sense, int n, double _Complex* a, int lda, double _Complex* b, int ldb, int* sdim, double _Complex* alpha, double _Complex* beta, double _Complex* vsl, int* ldvsl, double _Complex* vsr, int* ldvsr, double* rconde, double* rcondv, double _Complex* work, int lwork, double* rwork, int* iwork, int liwork, int* bwork, int* info) {
    /* stub — underlying zggesx not compiled */
    return;
}


/* zggev */
/* Forward declaration */
FBR_EXPORT void cblas_zggev(char jobvl, char jobvr, int n, double _Complex* a, int lda, double _Complex* b, int ldb, double _Complex* alpha, double _Complex* beta, double _Complex* vl, int ldvl, double _Complex* vr, int ldvr, double _Complex* work, int lwork, double* rwork, int* info) {
    /* stub — underlying zggev not compiled */
    return;
}


/* zggevx */
/* Forward declaration */
FBR_EXPORT void cblas_zggevx(char balanc, char jobvl, char jobvr, char sense, int n, double _Complex* a, int lda, double _Complex* b, int ldb, double _Complex* alpha, double _Complex* beta, double _Complex* vl, int ldvl, double _Complex* vr, int ldvr, int ilo, int ihi, double* lscale, double* rscale, double* abnrm, double* bbnrm, double* rconde, double* rcondv, double _Complex* work, int lwork, double* rwork, int* iwork, int* bwork, int* info) {
    /* stub — underlying zggevx not compiled */
    return;
}


/* zggglm */
FBR_EXPORT void cblas_zggglm(int n, int m, int p, double _Complex *a, int lda, double _Complex *b, int ldb,
                              double _Complex *d, double _Complex *x, double _Complex *y,
                              double _Complex *work, int lwork, int *info) {
    (void)n; (void)m; (void)p; (void)a; (void)lda; (void)b; (void)ldb;
    (void)d; (void)x; (void)y; (void)work; (void)lwork;
    if (info) *info = -999; /* stub */
}


/* zgglse */
FBR_EXPORT void cblas_zgglse(int m, int n, int p, double _Complex *a, int lda, double _Complex *b, int ldb,
                              double _Complex *c, double _Complex *d, double _Complex *x,
                              double _Complex *work, int lwork, int *info) {
    (void)m; (void)n; (void)p; (void)a; (void)lda; (void)b; (void)ldb;
    (void)c; (void)d; (void)x; (void)work; (void)lwork;
    if (info) *info = -999; /* stub */
}

/* zgtsv */
FBR_EXPORT void cblas_zgtsv(int n, int nrhs, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *b, int ldb, int *info) {
    if (n < 0) {
        if (info)
            *info = -1;
        return;
    }
    if (nrhs < 0) {
        if (info)
            *info = -2;
        return;
    }
    if (info)
        *info = 0;
    if (n == 0)
        return;
    /* Allocate working arrays for LU factors */
    double _Complex *du2 = (double _Complex *)calloc((size_t)(n > 1 ? n - 2 : 0), sizeof(double _Complex));
    int *ipiv = (int *)malloc((size_t)n * sizeof(int));
    if (!du2 && n > 2) {
        free(ipiv);
        if (info)
            *info = -999;
        return;
    }
    if (!ipiv) {
        free(du2);
        if (info)
            *info = -999;
        return;
    }
    int _info = 0;
    /* Factor tridiagonal: overwrites dl, d, du + fills du2/ipiv */
    int rc = zgttrf_ref(n, dl, d, du, du2, ipiv, &_info);
    if (_info != 0) {
        free(du2);
        free(ipiv);
        if (info)
            *info = _info;
        return;
    }
    (void)rc;
    /* Solve A * X = B */
    zgttrs_ref('N', n, nrhs, dl, d, du, du2, ipiv, b, ldb, &_info);
    free(du2);
    free(ipiv);
    if (info)
        *info = _info;
}


/* zgtsvx */
/* Forward declaration */
FBR_EXPORT void cblas_zgtsvx(char fact, char trans, int n, int nrhs, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *dlf, double _Complex *df, double _Complex *duf, double _Complex *du2, int *ipiv, double _Complex *b, int ldb, double _Complex *x, int *ldx, double rcond, double *ferr, double *berr, double _Complex *work, double *rwork, int *iwork, int *info) {
    /* stub — underlying zgtsvx not compiled */
    if (info) *info = -999;
}


/* zhbev */
/* Forward declaration */
extern void zhbev(char *jobz, char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork, int *info);
FBR_EXPORT void cblas_zhbev(char jobz, char uplo, int n, int kd, double _Complex *ab, int ldab, double *w, double _Complex *z, int ldz, double _Complex *work, double *rwork, int *info) {
    char _jobz = jobz;
    char _uplo = uplo;
    int _n = n;
    int _kd = kd;
    int _ldab = ldab;
    int _ldz = ldz;
    zhbev(&_jobz, &_uplo, &_n, &_kd, ab, &_ldab, w, z, &_ldz, work, rwork, info);
}

/* zhbevd */
/* Forward declaration */
extern void zhbevd(char *jobz, char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, double *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void cblas_zhbevd(char jobz, char uplo, int n, int kd, double _Complex *ab, int ldab, double *w, double _Complex *z, int ldz, double _Complex *work, int lwork, double *rwork, int lrwork, int *iwork, int liwork, int *info) {
    char _jobz = jobz;
    char _uplo = uplo;
    int _n = n;
    int _kd = kd;
    int _ldab = ldab;
    int _ldz = ldz;
    int _lwork = lwork;
    int _lrwork = lrwork;
    int _liwork = liwork;
    zhbevd(&_jobz, &_uplo, &_n, &_kd, ab, &_ldab, w, z, &_ldz, work, &_lwork, rwork, &_lrwork, iwork, &_liwork, info);
}

/* zhbevx */
/* Forward declaration */
extern void zhbevx(char *jobz, char *range, char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, double _Complex *q, int *ldq, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork, int *iwork, int *ifail, int *info);
FBR_EXPORT void cblas_zhbevx(char jobz, char range, char uplo, int n, int kd, double _Complex *ab, int ldab, double _Complex *q, int ldq, double *vl, double *vu, int il, int iu, double abstol, int m, double *w, double _Complex *z, int ldz, double _Complex *work, double *rwork, int *iwork, int *ifail, int *info) {
    char _jobz = jobz;
    char _range = range;
    char _uplo = uplo;
    int _n = n;
    int _kd = kd;
    int _ldab = ldab;
    int _ldq = ldq;
    int _il = il;
    int _iu = iu;
    double _abstol = abstol;
    int _m = m;
    int _ldz = ldz;
    zhbevx(&_jobz, &_range, &_uplo, &_n, &_kd, ab, &_ldab, q, &_ldq, vl, vu, &_il, &_iu, &_abstol, &_m, w, z, &_ldz, work, rwork, iwork, ifail, info);
}

/* zhbgv */
/* Forward declaration */
extern void zhbgv(char *jobz, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab, double _Complex *bb, int *ldbb, double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork, int *info);
FBR_EXPORT void cblas_zhbgv(char jobz, char uplo, int n, int *ka, int kb, double _Complex *ab, int ldab, double _Complex *bb, int *ldbb, double *w, double _Complex *z, int ldz, double _Complex *work, double *rwork, int *info) {
    char _jobz = jobz;
    char _uplo = uplo;
    int _n = n;
    int _kb = kb;
    int _ldab = ldab;
    int _ldz = ldz;
    zhbgv(&_jobz, &_uplo, &_n, ka, &_kb, ab, &_ldab, bb, ldbb, w, z, &_ldz, work, rwork, info);
}

/* zhbgvd */
/* Forward declaration */
extern void zhbgvd(char *jobz, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab, double _Complex *bb, int *ldbb, double *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void cblas_zhbgvd(char jobz, char uplo, int n, int *ka, int kb, double _Complex *ab, int ldab, double _Complex *bb, int *ldbb, double *w, double _Complex *z, int ldz, double _Complex *work, int lwork, double *rwork, int lrwork, int *iwork, int liwork, int *info) {
    char _jobz = jobz;
    char _uplo = uplo;
    int _n = n;
    int _kb = kb;
    int _ldab = ldab;
    int _ldz = ldz;
    int _lwork = lwork;
    int _lrwork = lrwork;
    int _liwork = liwork;
    zhbgvd(&_jobz, &_uplo, &_n, ka, &_kb, ab, &_ldab, bb, ldbb, w, z, &_ldz, work, &_lwork, rwork, &_lrwork, iwork, &_liwork, info);
}

/* zhbgvx */
/* Forward declaration */
extern void zhbgvx(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab, double _Complex *bb, int *ldbb, double _Complex *q, int *ldq, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork, int *iwork, int *ifail, int *info);
FBR_EXPORT void cblas_zhbgvx(char jobz, char range, char uplo, int n, int *ka, int kb, double _Complex *ab, int ldab, double _Complex *bb, int *ldbb, double _Complex *q, int ldq, double *vl, double *vu, int il, int iu, double abstol, int m, double *w, double _Complex *z, int ldz, double _Complex *work, double *rwork, int *iwork, int *ifail, int *info) {
    char _jobz = jobz;
    char _range = range;
    char _uplo = uplo;
    int _n = n;
    int _kb = kb;
    int _ldab = ldab;
    int _ldq = ldq;
    int _il = il;
    int _iu = iu;
    double _abstol = abstol;
    int _m = m;
    int _ldz = ldz;
    zhbgvx(&_jobz, &_range, &_uplo, &_n, ka, &_kb, ab, &_ldab, bb, ldbb, q, &_ldq, vl, vu, &_il, &_iu, &_abstol, &_m, w, z, &_ldz, work, rwork, iwork, ifail, info);
}

/* zheevr */
/* Forward declaration */
FBR_EXPORT void cblas_zheevr(char jobz, char range, char uplo, int n, double _Complex *a, int lda, double *vl, double *vu, int il, int iu, double abstol, int m, double *w, double _Complex *z, int ldz, int *isuppz, double _Complex *work, int lwork, double *rwork, int lrwork, int *iwork, int liwork, int *info) {
    /* stub — underlying zheevr not compiled */
    if (info) *info = -999;
}


/* zhesvxx */
/* Forward declaration */
FBR_EXPORT void cblas_zhesvxx(int n, int *info) {
    /* stub — underlying zhesvxx not compiled */
    if (info) *info = -999;
}


/* zhpev */
/* Forward declaration */
extern void zhpev(int *n, double _Complex *a, int *lda, int *info);
FBR_EXPORT void cblas_zhpev(int n, double _Complex *a, int lda, int *info) {
    int _n = n;
    int _lda = lda;
    zhpev(&_n, a, &_lda, info);
}

/* zhpevd */
/* Forward declaration */
extern void zhpevd(int *n, double _Complex *a, int *lda, int *info);
FBR_EXPORT void cblas_zhpevd(int n, double _Complex *a, int lda, int *info) {
    int _n = n;
    int _lda = lda;
    zhpevd(&_n, a, &_lda, info);
}

/* zhpevx */
/* Forward declaration */
extern void zhpevx(int *n, double _Complex *a, int *lda, int *info);
FBR_EXPORT void cblas_zhpevx(int n, double _Complex *a, int lda, int *info) {
    int _n = n;
    int _lda = lda;
    zhpevx(&_n, a, &_lda, info);
}

/* zhpgv */
/* Forward declaration */
extern void zhpgv(int *n, double _Complex *a, int *lda, int *info);
FBR_EXPORT void cblas_zhpgv(int n, double _Complex *a, int lda, int *info) {
    int _n = n;
    int _lda = lda;
    zhpgv(&_n, a, &_lda, info);
}

/* zhpgvd */
/* Forward declaration */
extern void zhpgvd(int *n, double _Complex *a, int *lda, int *info);
FBR_EXPORT void cblas_zhpgvd(int n, double _Complex *a, int lda, int *info) {
    int _n = n;
    int _lda = lda;
    zhpgvd(&_n, a, &_lda, info);
}

/* zhpgvx */
/* Forward declaration */
extern void zhpgvx(int *n, double _Complex *a, int *lda, int *info);
FBR_EXPORT void cblas_zhpgvx(int n, double _Complex *a, int lda, int *info) {
    int _n = n;
    int _lda = lda;
    zhpgvx(&_n, a, &_lda, info);
}

/* zhpsv */
/* Forward declaration */
extern void zhpsv(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb, int *info);
FBR_EXPORT void cblas_zhpsv(char uplo, int n, int nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int ldb, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    zhpsv(&_uplo, &_n, &_nrhs, ap, ipiv, b, &_ldb, info);
}

/* zhseqr */
/* Forward declaration */
FBR_EXPORT int cblas_zhseqr(char job, char compz, int n, int ilo, int ihi, double _Complex *h, int ldh, double _Complex *w, double _Complex *z, int ldz, double _Complex *work, int lwork, int *info) {
    /* stub — underlying zhseqr_ref not compiled */
    return -999;
}


/* zpbsv — banded Cholesky solve, complex double */
FBR_EXPORT void cblas_zpbsv(char uplo, int n, int kd, int nrhs, double _Complex *ab, int ldab, double _Complex *b, int ldb, int *info) {
    int rc = zpbtrf_ref(uplo, n, kd, ab, ldab);
    if (rc != 0) { if (info) *info = rc; return; }
    rc = zpbtrs_ref(uplo, n, kd, nrhs, ab, ldab, b, ldb);
    if (info) *info = rc;
}

/* zpbsvx */
/* Forward declaration */
FBR_EXPORT void cblas_zpbsvx(char fact, char uplo, int n, int kd, int nrhs, double _Complex* ab, int ldab, double _Complex* afb, int ldafb, char equed, double* s, double _Complex* b, int ldb, double _Complex* x, int* ldx, double rcond, double* ferr, double* berr, double _Complex* work, double* rwork, int* info) {
    /* stub — underlying zpbsvx not compiled */
    return;
}


/* zposv */
/* Forward declaration */
extern void zposv(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb, int *info);
/* zposv — Cholesky solve, complex double */
FBR_EXPORT void cblas_zposv(char uplo, int n, int nrhs, double _Complex *a, int lda, double _Complex *b, int ldb, int *info) {
    int rc = zpotrf_ref(uplo, n, a, lda);
    if (rc != 0) { if (info) *info = rc; return; }
    rc = zpotrs_ref(uplo, n, a, lda, b, ldb, nrhs);
    if (info) *info = rc;
}

/* zposvxx */
/* Forward declaration */
FBR_EXPORT void cblas_zposvxx(int n, int *info) {
    /* stub — underlying zposvxx not compiled */
    if (info) *info = -999;
}


/* zppsv — packed Cholesky solve, complex double */
FBR_EXPORT void cblas_zppsv(char uplo, int n, int nrhs, double _Complex *ap, double _Complex *b, int ldb, int *info) {
    int rc = zpptrf_ref(uplo, n, ap);
    if (rc != 0) { if (info) *info = rc; return; }
    rc = zpptrs_ref(uplo, n, nrhs, ap, b, ldb);
    if (info) *info = rc;
}

/* zppsvx */
/* Forward declaration */
FBR_EXPORT void cblas_zppsvx(char fact, char uplo, int n, int nrhs, double _Complex* ap, double _Complex* afp, char equed, double* s, double _Complex* b, int ldb, double _Complex* x, int* ldx, double rcond, double* ferr, double* berr, double _Complex* work, double* rwork, int* info) {
    /* stub — underlying zppsvx not compiled */
    return;
}


/* zptsv — tridiagonal Hermitian PD solve, complex double */
FBR_EXPORT void cblas_zptsv(int n, int nrhs, double *d, double _Complex *e, double _Complex *b, int ldb, int *info) {
    int _info = 0;
    zpttrf_ref(n, d, e, &_info);
    if (_info != 0) { if (info) *info = _info; return; }
    zpttrs_ref('L', n, nrhs, d, e, b, ldb, &_info);
    if (info) *info = _info;
}

/* zptsvx */
/* Forward declaration */
extern void zptsvx(char *fact, int *n, int *nrhs, double *d, double _Complex *e, double *df, double _Complex *ef, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr, double *berr, double _Complex *work, int *info);
FBR_EXPORT void cblas_zptsvx(char fact, int n, int nrhs, double *d, double _Complex *e, double *df, double _Complex *ef, double _Complex *b, int ldb, double _Complex *x, int *ldx, double rcond, double *ferr, double *berr, double _Complex *work, int *info) {
    char _fact = fact;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    double _rcond = rcond;
    zptsvx(&_fact, &_n, &_nrhs, d, e, df, ef, b, &_ldb, x, ldx, &_rcond, ferr, berr, work, info);
}

/* zspsv */
/* Forward declaration */
extern void zspsv(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb, int *info);
FBR_EXPORT void cblas_zspsv(char uplo, int n, int nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int ldb, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    zspsv(&_uplo, &_n, &_nrhs, ap, ipiv, b, &_ldb, info);
}

/* zsygv */
/* Forward declaration */
extern void zsygv(void);
FBR_EXPORT void cblas_zsygv(void) {
    zsygv();
}

/* zsygvd */
/* Forward declaration */
extern void zsygvd(void);
FBR_EXPORT void cblas_zsygvd(void) {
    zsygvd();
}

/* zsygvx */
/* Forward declaration */
extern void zsygvx(void);
FBR_EXPORT void cblas_zsygvx(void) {
    zsygvx();
}

/* zsysvxx */
/* Forward declaration */
FBR_EXPORT void cblas_zsysvxx(int n, int *info) {
    /* stub — underlying zsysvxx not compiled */
    if (info) *info = -999;
}


/* ztrevc */
/* Forward declaration */
FBR_EXPORT int cblas_ztrevc(char side, char howmny, int *select, int n, double _Complex *t, int ldt, double _Complex *vl, int ldvl, double _Complex *vr, int ldvr, int mm, int *m, double _Complex *work, double *rwork, int *info) {
    /* stub — underlying ztrevc_ref not compiled */
    return -999;
}


/* ===== Phase 6 batch 2: 6 new exported cblas_ wrappers (stubs — no implementation) ===== */

/* cgels - complex general least squares (single) */
FBR_EXPORT void cblas_cgels(char trans, int m, int n, int nrhs, float _Complex *a, int lda,
                             float _Complex *b, int ldb, float _Complex *work, int lwork, int *info) {
    (void)trans; (void)m; (void)n; (void)nrhs; (void)a; (void)lda;
    (void)b; (void)ldb; (void)work; (void)lwork;
    if (info) *info = -999; /* stub */
}

/* zgels - complex general least squares (double) */
FBR_EXPORT void cblas_zgels(char trans, int m, int n, int nrhs, double _Complex *a, int lda,
                             double _Complex *b, int ldb, double _Complex *work, int lwork, int *info) {
    (void)trans; (void)m; (void)n; (void)nrhs; (void)a; (void)lda;
    (void)b; (void)ldb; (void)work; (void)lwork;
    if (info) *info = -999; /* stub */
}

/* sgelss - minimum norm least squares via SVD (single) */
FBR_EXPORT void cblas_sgelss(int m, int n, int nrhs, float *a, int lda, float *b, int ldb,
                              float *s, float rcond, int *rank, float *work, int lwork, int *info) {
    (void)m; (void)n; (void)nrhs; (void)a; (void)lda; (void)b; (void)ldb;
    (void)s; (void)rcond; (void)rank; (void)work; (void)lwork;
    if (info) *info = -999; /* stub */
}

/* dgelss - minimum norm least squares via SVD (double) */
FBR_EXPORT void cblas_dgelss(int m, int n, int nrhs, double *a, int lda, double *b, int ldb,
                              double *s, double rcond, int *rank, double *work, int lwork, int *info) {
    (void)m; (void)n; (void)nrhs; (void)a; (void)lda; (void)b; (void)ldb;
    (void)s; (void)rcond; (void)rank; (void)work; (void)lwork;
    if (info) *info = -999; /* stub */
}

/* cgelss - minimum norm least squares via SVD (complex single) */
FBR_EXPORT void cblas_cgelss(int m, int n, int nrhs, float _Complex *a, int lda, float _Complex *b, int ldb,
                              float *s, float rcond, int *rank, float _Complex *work, int lwork,
                              float *rwork, int *info) {
    (void)m; (void)n; (void)nrhs; (void)a; (void)lda; (void)b; (void)ldb;
    (void)s; (void)rcond; (void)rank; (void)work; (void)lwork; (void)rwork;
    if (info) *info = -999; /* stub */
}

/* zgelss - minimum norm least squares via SVD (complex double) */
FBR_EXPORT void cblas_zgelss(int m, int n, int nrhs, double _Complex *a, int lda, double _Complex *b, int ldb,
                              double *s, double rcond, int *rank, double _Complex *work, int lwork,
                              double *rwork, int *info) {
    (void)m; (void)n; (void)nrhs; (void)a; (void)lda; (void)b; (void)ldb;
    (void)s; (void)rcond; (void)rank; (void)work; (void)lwork; (void)rwork;
    if (info) *info = -999; /* stub */
}
