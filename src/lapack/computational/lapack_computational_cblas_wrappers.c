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

/* ============================================================ */
/* Cat-3 wrappers: geqp3, gerqf, sormbr                        */
/* ============================================================ */

int sgeqp3_ref(int m, int n, float *a, int lda, int *jpvt, float *tau);
int dgeqp3_ref(int m, int n, double *a, int lda, int *jpvt, double *tau);
int cgeqp3_ref(int m, int n, float _Complex *a, int lda, int *jpvt, float _Complex *tau);
int zgeqp3_ref(int m, int n, double _Complex *a, int lda, int *jpvt, double _Complex *tau);
int sgerqf_ref(int m, int n, float *a, int lda, float *tau);
int dgerqf_ref(int m, int n, double *a, int lda, double *tau);
int cgerqf_ref(int m, int n, float _Complex *a, int lda, float _Complex *tau);
int zgerqf_ref(int m, int n, double _Complex *a, int lda, double _Complex *tau);
int sormbr_ref(char vect, char side, char trans, int m, int n, int k, const float *a, int lda, const float *tau,
               float *c, int ldc, float *work, int lwork, int *info);

FBR_EXPORT int cblas_sgeqp3(int layout, int m, int n, float *a, int lda, int *jpvt, float *tau, float *work, int lwork,
                            int *info) {
    (void)layout;
    (void)work;
    (void)lwork;
    int ret = sgeqp3_ref(m, n, a, lda, jpvt, tau);
    if (info)
        *info = ret;
    return ret;
}

FBR_EXPORT int cblas_dgeqp3(int layout, int m, int n, double *a, int lda, int *jpvt, double *tau, double *work,
                            int lwork, int *info) {
    (void)layout;
    (void)work;
    (void)lwork;
    int ret = dgeqp3_ref(m, n, a, lda, jpvt, tau);
    if (info)
        *info = ret;
    return ret;
}

FBR_EXPORT int cblas_cgeqp3(int layout, int m, int n, float_complex *a, int lda, int *jpvt, float_complex *tau,
                            float_complex *work, int lwork, float *rwork, int *info) {
    (void)layout;
    (void)work;
    (void)lwork;
    (void)rwork;
    int ret = cgeqp3_ref(m, n, (float _Complex *)a, lda, jpvt, (float _Complex *)tau);
    if (info)
        *info = ret;
    return ret;
}

FBR_EXPORT int cblas_zgeqp3(int layout, int m, int n, double_complex *a, int lda, int *jpvt, double_complex *tau,
                            double_complex *work, int lwork, double *rwork, int *info) {
    (void)layout;
    (void)work;
    (void)lwork;
    (void)rwork;
    int ret = zgeqp3_ref(m, n, (double _Complex *)a, lda, jpvt, (double _Complex *)tau);
    if (info)
        *info = ret;
    return ret;
}

FBR_EXPORT int cblas_sgerqf(int layout, int m, int n, float *a, int lda, float *tau, float *work, int lwork,
                            int *info) {
    (void)layout;
    (void)work;
    (void)lwork;
    int ret = sgerqf_ref(m, n, a, lda, tau);
    if (info)
        *info = ret;
    return ret;
}

FBR_EXPORT int cblas_dgerqf(int layout, int m, int n, double *a, int lda, double *tau, double *work, int lwork,
                            int *info) {
    (void)layout;
    (void)work;
    (void)lwork;
    int ret = dgerqf_ref(m, n, a, lda, tau);
    if (info)
        *info = ret;
    return ret;
}

FBR_EXPORT int cblas_cgerqf(int layout, int m, int n, float_complex *a, int lda, float_complex *tau,
                            float_complex *work, int lwork, int *info) {
    (void)layout;
    (void)work;
    (void)lwork;
    int ret = cgerqf_ref(m, n, (float _Complex *)a, lda, (float _Complex *)tau);
    if (info)
        *info = ret;
    return ret;
}

FBR_EXPORT int cblas_zgerqf(int layout, int m, int n, double_complex *a, int lda, double_complex *tau,
                            double_complex *work, int lwork, int *info) {
    (void)layout;
    (void)work;
    (void)lwork;
    int ret = zgerqf_ref(m, n, (double _Complex *)a, lda, (double _Complex *)tau);
    if (info)
        *info = ret;
    return ret;
}

FBR_EXPORT int cblas_sormbr(int layout, char vect, int side, int trans, int m, int n, int k, const float *a, int lda,
                            const float *tau, float *c, int ldc, float *work, int lwork, int *info) {
    (void)layout;
    return sormbr_ref(vect, fb_side_c(side), fb_trans_c(trans), m, n, k, a, lda, tau, c, ldc, work, lwork, info);
}

/* ── Auto-generated wrappers (Cat3/Cat4 gap fill) ── */

/* cbdsqr */
/* Forward declaration */
extern void cbdsqr(int *info);
FBR_EXPORT void cblas_cbdsqr(int *info) {
    cbdsqr(info);
}

/* cgbcon */
/* Forward declaration */
extern void cgbcon(int *info);
FBR_EXPORT void cblas_cgbcon(int *info) {
    cgbcon(info);
}

/* cgbequ */
/* Forward declaration */
extern void cgbequ(int *info);
FBR_EXPORT void cblas_cgbequ(int *info) {
    cgbequ(info);
}

/* cgbrfs */
/* Forward declaration */
extern void cgbrfs(int *info);
FBR_EXPORT void cblas_cgbrfs(int *info) {
    cgbrfs(info);
}

/* cgbtrf */
/* Forward declaration */
extern void cgbtrf(const int *m, const int *n, const int *kl, const int *ku, float _Complex *ab, const int *ldab,
                   int *ipiv, int *info);
FBR_EXPORT void cblas_cgbtrf(int m, int n, int kl, int ku, float _Complex *ab, int ldab, int *ipiv, int *info) {
    int _m = m;
    int _n = n;
    int _kl = kl;
    int _ku = ku;
    int _ldab = ldab;
    cgbtrf(&_m, &_n, &_kl, &_ku, ab, &_ldab, ipiv, info);
}

/* cgbtrs */
/* Forward declaration */
extern void cgbtrs(int *info);
FBR_EXPORT void cblas_cgbtrs(int *info) {
    cgbtrs(info);
}

/* cgebak */
/* Forward declaration */
extern void cgebak(int *info);
FBR_EXPORT void cblas_cgebak(int *info) {
    cgebak(info);
}

/* cgebal */
/* Forward declaration */
extern void cgebal(int *info);
FBR_EXPORT void cblas_cgebal(int *info) {
    cgebal(info);
}

/* cgebd2 */
/* Forward declaration */
extern void cgebd2(int *info);
FBR_EXPORT void cblas_cgebd2(int *info) {
    cgebd2(info);
}

/* cgecon */
/* Forward declaration */
extern void cgecon(int *info);
FBR_EXPORT void cblas_cgecon(int *info) {
    cgecon(info);
}

/* cgeequ */
/* Forward declaration */
extern void cgeequ(int *info);
FBR_EXPORT void cblas_cgeequ(int *info) {
    cgeequ(info);
}

/* cgehd2 */
/* Forward declaration */
extern void cgehd2(int *info);
FBR_EXPORT void cblas_cgehd2(int *info) {
    cgehd2(info);
}

/* cgelq2 */
/* Forward declaration */
extern void cgelq2(int *info);
FBR_EXPORT void cblas_cgelq2(int *info) {
    cgelq2(info);
}

/* cgeql2 */
/* Forward declaration */
extern void cgeql2(int *info);
FBR_EXPORT void cblas_cgeql2(int *info) {
    cgeql2(info);
}

/* cgeqlf */
/* Forward declaration */
extern void cgeqlf(int *info);
FBR_EXPORT void cblas_cgeqlf(int *info) {
    cgeqlf(info);
}

/* cgeqpf */
/* Forward declaration */
extern void cgeqpf(int *info);
FBR_EXPORT void cblas_cgeqpf(int *info) {
    cgeqpf(info);
}

/* cgerfs */
/* Forward declaration */
extern void cgerfs(int *info);
FBR_EXPORT void cblas_cgerfs(int *info) {
    cgerfs(info);
}

/* cgerq2 */
/* Forward declaration */
extern void cgerq2(int *info);
FBR_EXPORT void cblas_cgerq2(int *info) {
    cgerq2(info);
}

/* cgghrd */
/* Forward declaration */
extern void cgghrd(int *info);
FBR_EXPORT void cblas_cgghrd(int *info) {
    cgghrd(info);
}

/* cgtcon */
/* Forward declaration */
extern void cgtcon(int *info);
FBR_EXPORT void cblas_cgtcon(int *info) {
    cgtcon(info);
}

/* cgtrfs */
/* Forward declaration */
extern void cgtrfs(int *info);
FBR_EXPORT void cblas_cgtrfs(int *info) {
    cgtrfs(info);
}

/* cgttrf */
/* Forward declaration */
extern void cgttrf(int *info);
FBR_EXPORT void cblas_cgttrf(int *info) {
    cgttrf(info);
}

/* cgttrs */
/* Forward declaration */
extern void cgttrs(int *info);
FBR_EXPORT void cblas_cgttrs(int *info) {
    cgttrs(info);
}

/* chbtrf */
/* Forward declaration */
extern void chbtrf(int *info);
FBR_EXPORT void cblas_chbtrf(int *info) {
    chbtrf(info);
}

/* checon */
/* Forward declaration */
extern void checon(int *info);
FBR_EXPORT void cblas_checon(int *info) {
    checon(info);
}

/* chegst */
/* Forward declaration */
extern void chegst(int *info);
FBR_EXPORT void cblas_chegst(int *info) {
    chegst(info);
}

/* cherfs */
/* Forward declaration */
extern void cherfs(int *info);
FBR_EXPORT void cblas_cherfs(int *info) {
    cherfs(info);
}

/* chetrf */
/* Forward declaration */
extern void chetrf(int *info);
FBR_EXPORT void cblas_chetrf(int *info) {
    chetrf(info);
}

/* chpcon */
/* Forward declaration */
extern void chpcon(int *info);
FBR_EXPORT void cblas_chpcon(int *info) {
    chpcon(info);
}

/* chprfs */
/* Forward declaration */
extern void chprfs(int *info);
FBR_EXPORT void cblas_chprfs(int *info) {
    chprfs(info);
}

/* chptrf */
/* Forward declaration */
extern void chptrf(int *info);
FBR_EXPORT void cblas_chptrf(int *info) {
    chptrf(info);
}

/* chptri */
/* Forward declaration */
extern void chptri(int *info);
FBR_EXPORT void cblas_chptri(int *info) {
    chptri(info);
}

/* chptrs */
/* Forward declaration */
extern void chptrs(int *info);
FBR_EXPORT void cblas_chptrs(int *info) {
    chptrs(info);
}

/* clabrd */
/* Forward declaration */
extern void clabrd(int *info);
FBR_EXPORT void cblas_clabrd(int *info) {
    clabrd(info);
}

/* cpbcon */
/* Forward declaration */
extern void cpbcon(int *info);
FBR_EXPORT void cblas_cpbcon(int *info) {
    cpbcon(info);
}

/* cpbequ */
/* Forward declaration */
extern void cpbequ(int *info);
FBR_EXPORT void cblas_cpbequ(int *info) {
    cpbequ(info);
}

/* cpbrfs */
/* Forward declaration */
extern void cpbrfs(int *info);
FBR_EXPORT void cblas_cpbrfs(int *info) {
    cpbrfs(info);
}

/* cpbtrf */
/* Forward declaration */
extern void cpbtrf(int *info);
FBR_EXPORT void cblas_cpbtrf(int *info) {
    cpbtrf(info);
}

/* cpbtrs */
/* Forward declaration */
extern void cpbtrs(const char *uplo, const int *n, const int *kd, const int *nrhs, const float _Complex *ab,
                   const int *ldab, float _Complex *b, const int *ldb, int *info);
FBR_EXPORT void cblas_cpbtrs(char uplo, int n, int kd, int nrhs, const float _Complex *ab, int ldab, float _Complex *b,
                             int ldb, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _kd = kd;
    int _nrhs = nrhs;
    int _ldab = ldab;
    int _ldb = ldb;
    cpbtrs(&_uplo, &_n, &_kd, &_nrhs, ab, &_ldab, b, &_ldb, info);
}

/* cpocon */
/* Forward declaration */
extern void cpocon(int *info);
FBR_EXPORT void cblas_cpocon(int *info) {
    cpocon(info);
}

/* cpoequ */
/* Forward declaration */
extern void cpoequ(int *info);
FBR_EXPORT void cblas_cpoequ(int *info) {
    cpoequ(info);
}

/* cporfs */
/* Forward declaration */
extern void cporfs(int *info);
FBR_EXPORT void cblas_cporfs(int *info) {
    cporfs(info);
}

/* cppcon */
/* Forward declaration */
extern void cppcon(int *info);
FBR_EXPORT void cblas_cppcon(int *info) {
    cppcon(info);
}

/* cppequ */
/* Forward declaration */
extern void cppequ(int *info);
FBR_EXPORT void cblas_cppequ(int *info) {
    cppequ(info);
}

/* cpprfs */
/* Forward declaration */
extern void cpprfs(int *info);
FBR_EXPORT void cblas_cpprfs(int *info) {
    cpprfs(info);
}

/* cpptrf */
/* Forward declaration */
extern void cpptrf(int *info);
FBR_EXPORT void cblas_cpptrf(int *info) {
    cpptrf(info);
}

/* cpptri */
/* Forward declaration */
extern void cpptri(int *info);
FBR_EXPORT void cblas_cpptri(int *info) {
    cpptri(info);
}

/* cpptrs */
/* Forward declaration */
extern void cpptrs(const char *uplo, const int *n, const int *nrhs, const float _Complex *ap, float _Complex *b,
                   const int *ldb, int *info);
FBR_EXPORT void cblas_cpptrs(char uplo, int n, int nrhs, const float _Complex *ap, float _Complex *b, int ldb,
                             int *info) {
    char _uplo = uplo;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    cpptrs(&_uplo, &_n, &_nrhs, ap, b, &_ldb, info);
}

/* cptcon */
/* Forward declaration */
extern void cptcon(int *info);
FBR_EXPORT void cblas_cptcon(int *info) {
    cptcon(info);
}

/* cptrfs */
/* Forward declaration */
extern void cptrfs(int *info);
FBR_EXPORT void cblas_cptrfs(int *info) {
    cptrfs(info);
}

/* cpttrf */
/* Forward declaration */
extern void cpttrf(int *info);
FBR_EXPORT void cblas_cpttrf(int *info) {
    cpttrf(info);
}

/* cpttrs */
/* Forward declaration */
extern void cpttrs(int *info);
FBR_EXPORT void cblas_cpttrs(int *info) {
    cpttrs(info);
}

/* cspcon */
/* Forward declaration */
extern void cspcon(int *info);
FBR_EXPORT void cblas_cspcon(int *info) {
    cspcon(info);
}

/* csptrf */
/* Forward declaration */
extern void csptrf(int *info);
FBR_EXPORT void cblas_csptrf(int *info) {
    csptrf(info);
}

/* csptri */
/* Forward declaration */
extern void csptri(int *info);
FBR_EXPORT void cblas_csptri(int *info) {
    csptri(info);
}

/* csptrs */
/* Forward declaration */
extern void csptrs(int *info);
FBR_EXPORT void cblas_csptrs(int *info) {
    csptrs(info);
}

/* cstedc */
/* Forward declaration */
extern void cstedc(int *info);
FBR_EXPORT void cblas_cstedc(int *info) {
    cstedc(info);
}

/* cstegr */
/* Forward declaration */
extern void cstegr(int *info);
FBR_EXPORT void cblas_cstegr(int *info) {
    cstegr(info);
}

/* cstein */
/* Forward declaration */
extern void cstein(int *info);
FBR_EXPORT void cblas_cstein(int *info) {
    cstein(info);
}

/* csteqr */
/* Forward declaration */
extern void csteqr(int *info);
FBR_EXPORT void cblas_csteqr(int *info) {
    csteqr(info);
}

/* csycon */
/* Forward declaration */
extern void csycon(int *info);
FBR_EXPORT void cblas_csycon(int *info) {
    csycon(info);
}

/* csygst */
/* Forward declaration */
extern void csygst(int *info);
FBR_EXPORT void cblas_csygst(int *info) {
    csygst(info);
}

/* csyrfs */
/* Forward declaration */
extern void csyrfs(int *info);
FBR_EXPORT void cblas_csyrfs(int *info) {
    csyrfs(info);
}

/* csytrd */
/* Forward declaration */
extern void csytrd(int *info);
FBR_EXPORT void cblas_csytrd(int *info) {
    csytrd(info);
}

/* csytrf */
/* Forward declaration */
extern void csytrf(int *info);
FBR_EXPORT void cblas_csytrf(int *info) {
    csytrf(info);
}

/* csytri */
/* Forward declaration */
extern void csytri(int *info);
FBR_EXPORT void cblas_csytri(int *info) {
    csytri(info);
}

/* csytri2 */
/* Forward declaration */
extern void csytri2(int *info);
FBR_EXPORT void cblas_csytri2(int *info) {
    csytri2(info);
}

/* csytrs */
/* Forward declaration */
extern void csytrs(int *info);
FBR_EXPORT void cblas_csytrs(int *info) {
    csytrs(info);
}

/* ctbcon */
/* Forward declaration */
extern void ctbcon(int *info);
FBR_EXPORT void cblas_ctbcon(int *info) {
    ctbcon(info);
}

/* ctbrfs */
/* Forward declaration */
extern void ctbrfs(int *info);
FBR_EXPORT void cblas_ctbrfs(int *info) {
    ctbrfs(info);
}

/* ctbtrs */
/* Forward declaration */
extern void ctbtrs(int *info);
FBR_EXPORT void cblas_ctbtrs(int *info) {
    ctbtrs(info);
}

/* ctgevc */
/* Forward declaration */
extern void ctgevc(int *info);
FBR_EXPORT void cblas_ctgevc(int *info) {
    ctgevc(info);
}

/* ctgexc */
/* Forward declaration */
extern void ctgexc(int *info);
FBR_EXPORT void cblas_ctgexc(int *info) {
    ctgexc(info);
}

/* ctgsen */
/* Forward declaration */
extern void ctgsen(int *info);
FBR_EXPORT void cblas_ctgsen(int *info) {
    ctgsen(info);
}

/* ctgsja */
/* Forward declaration */
extern void ctgsja(int *info);
FBR_EXPORT void cblas_ctgsja(int *info) {
    ctgsja(info);
}

/* ctgsna */
/* Forward declaration */
extern void ctgsna(int *info);
FBR_EXPORT void cblas_ctgsna(int *info) {
    ctgsna(info);
}

/* ctgsy2 */
/* Forward declaration */
extern void ctgsy2(int *info);
FBR_EXPORT void cblas_ctgsy2(int *info) {
    ctgsy2(info);
}

/* ctgsyl */
/* Forward declaration */
extern void ctgsyl(int *info);
FBR_EXPORT void cblas_ctgsyl(int *info) {
    ctgsyl(info);
}

/* ctpcon */
/* Forward declaration */
extern void ctpcon(int *info);
FBR_EXPORT void cblas_ctpcon(int *info) {
    ctpcon(info);
}

/* ctptri */
/* Forward declaration */
extern void ctptri(int *info);
FBR_EXPORT void cblas_ctptri(int *info) {
    ctptri(info);
}

/* ctptrs */
/* Forward declaration */
extern void ctptrs(int *info);
FBR_EXPORT void cblas_ctptrs(int *info) {
    ctptrs(info);
}

/* ctrcon */
/* Forward declaration */
extern void ctrcon(int *info);
FBR_EXPORT void cblas_ctrcon(int *info) {
    ctrcon(info);
}

/* ctrrfs */
/* Forward declaration */
extern void ctrrfs(int *info);
FBR_EXPORT void cblas_ctrrfs(int *info) {
    ctrrfs(info);
}

/* ctzrzf */
/* Forward declaration */
extern void ctzrzf(int *info);
FBR_EXPORT void cblas_ctzrzf(int *info) {
    ctzrzf(info);
}

/* cung2l */
/* Forward declaration */
extern void cung2l(int *info);
FBR_EXPORT void cblas_cung2l(int *info) {
    cung2l(info);
}

/* cungbr */
/* Forward declaration */
extern void cungbr(int *info);
FBR_EXPORT void cblas_cungbr(int *info) {
    cungbr(info);
}

/* cunghr */
/* Forward declaration */
extern void cunghr(int *info);
FBR_EXPORT void cblas_cunghr(int *info) {
    cunghr(info);
}

/* cungl2 */
/* Forward declaration */
extern void cungl2(int *info);
FBR_EXPORT void cblas_cungl2(int *info) {
    cungl2(info);
}

/* cunglq */
/* Forward declaration */
extern void cunglq(int *info);
FBR_EXPORT void cblas_cunglq(int *info) {
    cunglq(info);
}

/* cungql */
/* Forward declaration */
extern void cungql(int *info);
FBR_EXPORT void cblas_cungql(int *info) {
    cungql(info);
}

/* cungr2 */
/* Forward declaration */
extern void cungr2(int *info);
FBR_EXPORT void cblas_cungr2(int *info) {
    cungr2(info);
}

/* cungrq */
/* Forward declaration */
extern void cungrq(int *info);
FBR_EXPORT void cblas_cungrq(int *info) {
    cungrq(info);
}

/* cungtr */
/* Forward declaration */
extern void cungtr(int *info);
FBR_EXPORT void cblas_cungtr(int *info) {
    cungtr(info);
}

/* cunmlq */
/* Forward declaration */
extern void cunmlq(int *info);
FBR_EXPORT void cblas_cunmlq(int *info) {
    cunmlq(info);
}

/* cunmql */
/* Forward declaration */
extern void cunmql(int *info);
FBR_EXPORT void cblas_cunmql(int *info) {
    cunmql(info);
}

/* cunmr3 */
/* Forward declaration */
extern void cunmr3(int *info);
FBR_EXPORT void cblas_cunmr3(int *info) {
    cunmr3(info);
}

/* cunmrq */
/* Forward declaration */
extern void cunmrq(int *info);
FBR_EXPORT void cblas_cunmrq(int *info) {
    cunmrq(info);
}

/* cunmrz */
/* Forward declaration */
extern void cunmrz(int *info);
FBR_EXPORT void cblas_cunmrz(int *info) {
    cunmrz(info);
}

/* dbdsdc */
/* Forward declaration */
extern void dbdsdc(int *info);
FBR_EXPORT void cblas_dbdsdc(int *info) {
    dbdsdc(info);
}

/* dgbequ */
/* Forward declaration */
extern void dgbequ(int *info);
FBR_EXPORT void cblas_dgbequ(int *info) {
    dgbequ(info);
}

/* dgebak */
/* Forward declaration */
extern void dgebak(int *info);
FBR_EXPORT void cblas_dgebak(int *info) {
    dgebak(info);
}

/* dgebal */
/* Forward declaration */
extern void dgebal(int *info);
FBR_EXPORT void cblas_dgebal(int *info) {
    dgebal(info);
}

/* dgebd2 */
/* Forward declaration */
extern void dgebd2(int *info);
FBR_EXPORT void cblas_dgebd2(int *info) {
    dgebd2(info);
}

/* dgecon */
/* Forward declaration */
extern void dgecon_(int *info);
FBR_EXPORT void cblas_dgecon(int *info) {
    dgecon_(info);
}

/* dgeesx */
/* Forward declaration */
extern void dgeesx(void);
FBR_EXPORT void cblas_dgeesx(void) {
    dgeesx();
}

/* dgeevx */
/* Forward declaration */
extern void dgeevx(void);
FBR_EXPORT void cblas_dgeevx(void) {
    dgeevx();
}

/* dgehd2 */
/* Forward declaration */
extern void dgehd2(int *info);
FBR_EXPORT void cblas_dgehd2(int *info) {
    dgehd2(info);
}

/* dgelq2 */
/* Forward declaration */
extern void dgelq2(int *info);
FBR_EXPORT void cblas_dgelq2(int *info) {
    dgelq2(info);
}

/* dgeql2 */
/* Forward declaration */
extern void dgeql2(int *info);
FBR_EXPORT void cblas_dgeql2(int *info) {
    dgeql2(info);
}

/* dgeqlf */
/* Forward declaration */
extern void dgeqlf(int *m, int *n, double *A, int *lda, double *tau, double *work, int *lwork, int *info);
FBR_EXPORT void cblas_dgeqlf(int m, int n, double *A, int lda, double *tau, double *work, int lwork, int *info) {
    int _m = m;
    int _n = n;
    int _lda = lda;
    int _lwork = lwork;
    dgeqlf(&_m, &_n, A, &_lda, tau, work, &_lwork, info);
}

/* dgerq2 */
/* Forward declaration */
extern void dgerq2(int *info);
FBR_EXPORT void cblas_dgerq2(int *info) {
    dgerq2(info);
}

/* dggesx */
/* Forward declaration */
extern void dggesx_();
FBR_EXPORT void cblas_dggesx(void) {
    dggesx_();
}

/* dggev — stub (dggev_ not yet implemented) */
FBR_EXPORT void cblas_dggev(char jobvl, char jobvr, int n, double *a, int lda, double *b, int ldb, double *alphar,
                            double *alphai, double *beta, double *vl, int ldvl, double *vr, int ldvr, double *work,
                            int lwork, int *info) {
    (void)jobvl;
    (void)jobvr;
    (void)n;
    (void)a;
    (void)lda;
    (void)b;
    (void)ldb;
    (void)alphar;
    (void)alphai;
    (void)beta;
    (void)vl;
    (void)ldvl;
    (void)vr;
    (void)ldvr;
    (void)work;
    (void)lwork;
    if (info)
        *info = -999;
}

/* dggevx */
/* Forward declaration */
extern void dggevx_();
FBR_EXPORT void cblas_dggevx(void) {
    dggevx_();
}

/* dgghrd */
/* Forward declaration */
extern void dgghrd(int *info);
FBR_EXPORT void cblas_dgghrd(int *info) {
    dgghrd(info);
}

/* dgtsv */
extern void dgtsv_(int *n, int *nrhs, double *dl, double *d, double *du, double *b, int *ldb, int *info);
FBR_EXPORT void cblas_dgtsv(int n, int nrhs, double *dl, double *d, double *du, double *b, int ldb, int *info) {
    int _n = n, _nrhs = nrhs, _ldb = ldb;
    dgtsv_(&_n, &_nrhs, dl, d, du, b, &_ldb, info);
}

/* dgttrf */
/* Forward declaration */
extern void dgttrf(const int *n, double *dl, double *d, double *du, double *du2, int *ipiv, int *info);
FBR_EXPORT void cblas_dgttrf(int n, double *dl, double *d, double *du, double *du2, int *ipiv, int *info) {
    int _n = n;
    dgttrf(&_n, dl, d, du, du2, ipiv, info);
}

/* dgttrs */
/* Forward declaration */
extern void dgttrs(const char *trans, const int *n, const int *nrhs, double *dl, double *d, double *du, double *du2,
                   const int *ipiv, double *B, const int *ldb, int *info);
FBR_EXPORT void cblas_dgttrs(char trans, int n, int nrhs, double *dl, double *d, double *du, double *du2,
                             const int *ipiv, double *B, int ldb, int *info) {
    char _trans = trans;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    dgttrs(&_trans, &_n, &_nrhs, dl, d, du, du2, ipiv, B, &_ldb, info);
}

/* dlabrd */
/* Forward declaration */
extern void dlabrd(int *info);
FBR_EXPORT void cblas_dlabrd(int *info) {
    dlabrd(info);
}

/* dlaed5 */
/* Forward declaration */
extern void dlaed5(int *i, double *d, double *z, double *delta, double *rho, double *dlam);
FBR_EXPORT void cblas_dlaed5(int i, double *d, double *z, double *delta, double *rho, double *dlam) {
    int _i = i;
    dlaed5(&_i, d, z, delta, rho, dlam);
}

/* dlaed6 */
/* Forward declaration */
extern void dlaed6(int *kniter, int *orgati, double *rho, double *d, double *z, double *finit, double *tau, int *info);
FBR_EXPORT void cblas_dlaed6(int *kniter, int *orgati, double *rho, double *d, double *z, double *finit, double *tau,
                             int *info) {
    dlaed6(kniter, orgati, rho, d, z, finit, tau, info);
}

/* dlahqr */
/* Forward declaration */
extern void dlahqr(char *job, char *compz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *wr, double *wi,
                   int *iloz, int *ihiz, double *z, int *ldz, int *info);
FBR_EXPORT void cblas_dlahqr(char job, char compz, int n, int ilo, int ihi, double *h, int ldh, double *wr, double *wi,
                             int *iloz, int *ihiz, double *z, int ldz, int *info) {
    char _job = job;
    char _compz = compz;
    int _n = n;
    int _ilo = ilo;
    int _ihi = ihi;
    int _ldh = ldh;
    int _ldz = ldz;
    dlahqr(&_job, &_compz, &_n, &_ilo, &_ihi, h, &_ldh, wr, wi, iloz, ihiz, z, &_ldz, info);
}

/* dlanhs */
/* Forward declaration */
extern void dlanhs(const char *norm, int *n, double *a, int *lda, double *work, double *result);
FBR_EXPORT void cblas_dlanhs(char norm, int n, double *a, int lda, double *work, double *result) {
    char _norm = norm;
    int _n = n;
    int _lda = lda;
    dlanhs(&_norm, &_n, a, &_lda, work, result);
}

/* dlaqps */
/* Forward declaration */
extern void dlaqps(int *m, int *n, int *offset, int *nb, int *kb, double *a, int *lda, int *jpvt, double *tau,
                   double *vn1, double *vn2, double *auxv, double *f, int *ldf, int *info);
FBR_EXPORT void cblas_dlaqps(int m, int n, int *offset, int nb, int kb, double *a, int lda, int *jpvt, double *tau,
                             double *vn1, double *vn2, double *auxv, double *f, int *ldf, int *info) {
    int _m = m;
    int _n = n;
    int _nb = nb;
    int _kb = kb;
    int _lda = lda;
    dlaqps(&_m, &_n, offset, &_nb, &_kb, a, &_lda, jpvt, tau, vn1, vn2, auxv, f, ldf, info);
}

/* dlarrf */
/* Forward declaration */
extern void dlarrf(void);
FBR_EXPORT void cblas_dlarrf(void) {
    dlarrf();
}

/* dlartv */
/* Forward declaration */
extern void dlartv(const int *n, double *x, const int *incx, double *y, const int *incy, const double *c,
                   const int *incc, const double *s, const int *incs);
FBR_EXPORT void cblas_dlartv(int n, double *x, int incx, double *y, int incy, const double *c, const int *incc,
                             const double *s, const int *incs) {
    int _n = n;
    int _incx = incx;
    int _incy = incy;
    dlartv(&_n, x, &_incx, y, &_incy, c, incc, s, incs);
}

/* dlasd0 */
/* Forward declaration */
extern void dlasd0(const int *n, const int *sqre, double *d, const double *e, double *u, const int *ldu, double *vt,
                   const int *ldvt, const int *smlsiz, int *iwork, double *work, int *info);
FBR_EXPORT void cblas_dlasd0(int n, const int *sqre, double *d, const double *e, double *u, int ldu, double *vt,
                             int ldvt, const int *smlsiz, int *iwork, double *work, int *info) {
    int _n = n;
    int _ldu = ldu;
    int _ldvt = ldvt;
    dlasd0(&_n, sqre, d, e, u, &_ldu, vt, &_ldvt, smlsiz, iwork, work, info);
}

/* dlasd1 */
/* Forward declaration */
extern void dlasd1(int *nl, int *nr, int *sqre, double *d, double *alpha, double *beta, double *u, int *ldu, double *vt,
                   int *ldvt, int *idxq, int *iwork, double *work, int *info);
FBR_EXPORT void cblas_dlasd1(int *nl, int *nr, int *sqre, double *d, double alpha, double beta, double *u, int ldu,
                             double *vt, int ldvt, int *idxq, int *iwork, double *work, int *info) {
    double _alpha = alpha;
    double _beta = beta;
    int _ldu = ldu;
    int _ldvt = ldvt;
    dlasd1(nl, nr, sqre, d, &_alpha, &_beta, u, &_ldu, vt, &_ldvt, idxq, iwork, work, info);
}

/* dlasd2 */
/* Forward declaration */
extern void dlasd2(const int *nl, const int *nr, const int *sqre, int *k, double *d, double *z, double *alpha,
                   double *beta, double *u, const int *ldu, double *vt, const int *ldvt, double *dsigma, double *u2,
                   const int *ldu2, double *vt2, const int *ldvt2, int *idxp, int *idx, int *idxc, int *idxq,
                   int *coltyp, int *info);
FBR_EXPORT void cblas_dlasd2(const int *nl, const int *nr, const int *sqre, int k, double *d, double *z, double alpha,
                             double beta, double *u, int ldu, double *vt, int ldvt, double *dsigma, double *u2,
                             int ldu2, double *vt2, int ldvt2, int *idxp, int *idx, int *idxc, int *idxq, int *coltyp,
                             int *info) {
    int _k = k;
    double _alpha = alpha;
    double _beta = beta;
    int _ldu = ldu;
    int _ldvt = ldvt;
    int _ldu2 = ldu2;
    int _ldvt2 = ldvt2;
    dlasd2(nl, nr, sqre, &_k, d, z, &_alpha, &_beta, u, &_ldu, vt, &_ldvt, dsigma, u2, &_ldu2, vt2, &_ldvt2, idxp, idx,
           idxc, idxq, coltyp, info);
}

/* dlasd3 */
/* Forward declaration */
extern void dlasd3(int *nl, int *nr, int *sqre, int *k, double *d, double *q, int *ldq, double *dsigma, double *u,
                   int *ldu, double *u2, int *ldu2, double *vt, int *ldvt, double *vt2, int *ldvt2, int *idxc,
                   int *ctot, double *z, int *info);
FBR_EXPORT void cblas_dlasd3(int *nl, int *nr, int *sqre, int k, double *d, double *q, int ldq, double *dsigma,
                             double *u, int ldu, double *u2, int ldu2, double *vt, int ldvt, double *vt2, int ldvt2,
                             int *idxc, int *ctot, double *z, int *info) {
    int _k = k;
    int _ldq = ldq;
    int _ldu = ldu;
    int _ldu2 = ldu2;
    int _ldvt = ldvt;
    int _ldvt2 = ldvt2;
    dlasd3(nl, nr, sqre, &_k, d, q, &_ldq, dsigma, u, &_ldu, u2, &_ldu2, vt, &_ldvt, vt2, &_ldvt2, idxc, ctot, z, info);
}

/* dlasd4 */
/* Forward declaration */
extern void dlasd4(int *n, double *d, double *z, double *delta, double *rho, double *sigma, double *work, int *info);
FBR_EXPORT void cblas_dlasd4(int n, double *d, double *z, double *delta, double *rho, double sigma, double *work,
                             int *info) {
    int _n = n;
    double _sigma = sigma;
    dlasd4(&_n, d, z, delta, rho, &_sigma, work, info);
}

/* dlasda */
/* Forward declaration */
extern void dlasda(int *icompq, int *smlsiz, int *n, int *sqre, double *d, double *e, double *u, int *ldu, double *vt,
                   int *ldvt, int *k, double *difl, double *difr, double *z, double *zw, double *work, int *iwork,
                   int *info);
FBR_EXPORT void cblas_dlasda(int *icompq, int *smlsiz, int n, int *sqre, double *d, double *e, double *u, int ldu,
                             double *vt, int ldvt, int k, double *difl, double *difr, double *z, double *zw,
                             double *work, int *iwork, int *info) {
    int _n = n;
    int _ldu = ldu;
    int _ldvt = ldvt;
    int _k = k;
    dlasda(icompq, smlsiz, &_n, sqre, d, e, u, &_ldu, vt, &_ldvt, &_k, difl, difr, z, zw, work, iwork, info);
}

/* dlasdq */
/* Forward declaration */
extern void dlasdq(const char *uplo, int *sqre, int *n, int *ncvt, int *nru, int *ncc, double *d, double *e, double *vt,
                   int *ldvt, double *u, int *ldu, double *c, int *ldc, double *work, int *info);
FBR_EXPORT void cblas_dlasdq(char uplo, int *sqre, int n, int *ncvt, int *nru, int *ncc, double *d, double *e,
                             double *vt, int ldvt, double *u, int ldu, double *c, int ldc, double *work, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _ldvt = ldvt;
    int _ldu = ldu;
    int _ldc = ldc;
    dlasdq(&_uplo, sqre, &_n, ncvt, nru, ncc, d, e, vt, &_ldvt, u, &_ldu, c, &_ldc, work, info);
}

/* dlasdt */
/* Forward declaration */
extern void dlasdt(int *n, int *lvl, int *lnode, int *inode, int *ndiml, int *ndimr, int *msub);
FBR_EXPORT void cblas_dlasdt(int n, int *lvl, int *lnode, int *inode, int *ndiml, int *ndimr, int *msub) {
    int _n = n;
    dlasdt(&_n, lvl, lnode, inode, ndiml, ndimr, msub);
}

/* dlasq1 */
/* Forward declaration */
extern void dlasq1(void);
FBR_EXPORT void cblas_dlasq1(void) {
    dlasq1();
}

/* dlasq2 */
/* Forward declaration */
extern void dlasq2(void);
FBR_EXPORT void cblas_dlasq2(void) {
    dlasq2();
}

/* dlasq3 */
/* Forward declaration */
extern void dlasq3(void);
FBR_EXPORT void cblas_dlasq3(void) {
    dlasq3();
}

/* dlasr */
/* Forward declaration */
extern void dlasr(const char *side, const char *pivot, const char *direct, const int *m, const int *n, const double *c,
                  const double *s, double *a, const int *lda);
FBR_EXPORT void cblas_dlasr(char side, const char *pivot, char direct, int m, int n, const double *c, const double *s,
                            double *a, int lda) {
    char _side = side;
    char _direct = direct;
    int _m = m;
    int _n = n;
    int _lda = lda;
    dlasr(&_side, pivot, &_direct, &_m, &_n, c, s, a, &_lda);
}

/* dlasv2 */
/* Forward declaration */
extern void dlasv2_(double *f, double *g, double *h, double *ssmin, double *ssmax,
                    double *snr, double *csr, double *sn, double *cs);
FBR_EXPORT void cblas_dlasv2(double f, double g, double h, double *ssmin, double *ssmax,
                              double *snr, double *csr, double *sn, double *cs) {
    dlasv2_(&f, &g, &h, ssmin, ssmax, snr, csr, sn, cs);
}

/* dorg2l */
/* Forward declaration */
extern void dorg2l(int *info);
FBR_EXPORT void cblas_dorg2l(int *info) {
    dorg2l(info);
}

/* dorgbr */
/* Forward declaration */
extern void dorgbr(const char *vect, const int *m, const int *n, const int *k, double *a, const int *lda,
                   const double *tau, double *work, const int *lwork, int *info);
FBR_EXPORT void cblas_dorgbr(char vect, int m, int n, int k, double *a, int lda, const double *tau, double *work,
                             int lwork, int *info) {
    char _vect = vect;
    int _m = m;
    int _n = n;
    int _k = k;
    int _lda = lda;
    int _lwork = lwork;
    dorgbr(&_vect, &_m, &_n, &_k, a, &_lda, tau, work, &_lwork, info);
}

/* dorgl2 */
/* Forward declaration */
extern void dorgl2(int *info);
FBR_EXPORT void cblas_dorgl2(int *info) {
    dorgl2(info);
}

/* dorgql */
/* Forward declaration */
extern void dorgql(const int *m, const int *n, const int *k, double *A, const int *lda, const double *tau, double *work,
                   const int *lwork, int *info);
FBR_EXPORT void cblas_dorgql(int m, int n, int k, double *A, int lda, const double *tau, double *work, int lwork,
                             int *info) {
    int _m = m;
    int _n = n;
    int _k = k;
    int _lda = lda;
    int _lwork = lwork;
    dorgql(&_m, &_n, &_k, A, &_lda, tau, work, &_lwork, info);
}

/* dorgr2 */
/* Forward declaration */
extern void dorgr2(int *info);
FBR_EXPORT void cblas_dorgr2(int *info) {
    dorgr2(info);
}

/* dorgrq */
/* Forward declaration */
extern void dorgrq(const int *m, const int *n, const int *k, double *A, const int *lda, const double *tau, double *work,
                   const int *lwork, int *info);
FBR_EXPORT void cblas_dorgrq(int m, int n, int k, double *A, int lda, const double *tau, double *work, int lwork,
                             int *info) {
    int _m = m;
    int _n = n;
    int _k = k;
    int _lda = lda;
    int _lwork = lwork;
    dorgrq(&_m, &_n, &_k, A, &_lda, tau, work, &_lwork, info);
}

/* dormlq */
/* Forward declaration */
extern void dormlq(const char *side, const char *trans, const int *m, const int *n, const int *k, const double *A,
                   const int *lda, const double *tau, double *C, const int *ldc, double *work, const int *lwork,
                   int *info);
FBR_EXPORT void cblas_dormlq(char side, char trans, int m, int n, int k, const double *A, int lda, const double *tau,
                             double *C, int ldc, double *work, int lwork, int *info) {
    char _side = side;
    char _trans = trans;
    int _m = m;
    int _n = n;
    int _k = k;
    int _lda = lda;
    int _ldc = ldc;
    int _lwork = lwork;
    dormlq(&_side, &_trans, &_m, &_n, &_k, A, &_lda, tau, C, &_ldc, work, &_lwork, info);
}

/* dormql */
/* Forward declaration */
extern void dormql(const char *side, const char *trans, const int *m, const int *n, const int *k, const double *A,
                   const int *lda, const double *tau, double *C, const int *ldc, double *work, const int *lwork,
                   int *info);
FBR_EXPORT void cblas_dormql(char side, char trans, int m, int n, int k, const double *A, int lda, const double *tau,
                             double *C, int ldc, double *work, int lwork, int *info) {
    char _side = side;
    char _trans = trans;
    int _m = m;
    int _n = n;
    int _k = k;
    int _lda = lda;
    int _ldc = ldc;
    int _lwork = lwork;
    dormql(&_side, &_trans, &_m, &_n, &_k, A, &_lda, tau, C, &_ldc, work, &_lwork, info);
}

/* dormr3 */
/* Forward declaration */
extern void dormr3(int *info);
FBR_EXPORT void cblas_dormr3(int *info) {
    dormr3(info);
}

/* dormrq */
/* Forward declaration */
extern void dormrq(const char *side, const char *trans, const int *m, const int *n, const int *k, const double *A,
                   const int *lda, const double *tau, double *C, const int *ldc, double *work, const int *lwork,
                   int *info);
FBR_EXPORT void cblas_dormrq(char side, char trans, int m, int n, int k, const double *A, int lda, const double *tau,
                             double *C, int ldc, double *work, int lwork, int *info) {
    char _side = side;
    char _trans = trans;
    int _m = m;
    int _n = n;
    int _k = k;
    int _lda = lda;
    int _ldc = ldc;
    int _lwork = lwork;
    dormrq(&_side, &_trans, &_m, &_n, &_k, A, &_lda, tau, C, &_ldc, work, &_lwork, info);
}

/* dormrz */
/* Forward declaration */
extern void dormrz(int *info);
FBR_EXPORT void cblas_dormrz(int *info) {
    dormrz(info);
}

/* dpbcon */
/* Forward declaration */
extern void dpbcon(int *info);
FBR_EXPORT void cblas_dpbcon(int *info) {
    dpbcon(info);
}

/* dpbequ */
/* Forward declaration */
extern void dpbequ(int *info);
FBR_EXPORT void cblas_dpbequ(int *info) {
    dpbequ(info);
}

/* dpbrfs */
/* Forward declaration */
extern void dpbrfs(int *info);
FBR_EXPORT void cblas_dpbrfs(int *info) {
    dpbrfs(info);
}

/* dpbtrf */
/* Forward declaration */
extern void dpbtrf(int *info);
FBR_EXPORT void cblas_dpbtrf(int *info) {
    dpbtrf(info);
}

/* dpbtrs */
/* Forward declaration */
extern void dpbtrs(const char *uplo, const int *n, const int *kd, const int *nrhs, const double *ab, const int *ldab,
                   double *b, const int *ldb, int *info);
FBR_EXPORT void cblas_dpbtrs(char uplo, int n, int kd, int nrhs, const double *ab, int ldab, double *b, int ldb,
                             int *info) {
    char _uplo = uplo;
    int _n = n;
    int _kd = kd;
    int _nrhs = nrhs;
    int _ldab = ldab;
    int _ldb = ldb;
    dpbtrs(&_uplo, &_n, &_kd, &_nrhs, ab, &_ldab, b, &_ldb, info);
}

/* dpocon */
/* Forward declaration */
extern void dpocon_(int *info);
FBR_EXPORT void cblas_dpocon(int *info) {
    dpocon_(info);
}

/* dporfs */
/* Forward declaration */
extern void dporfs_(int *info);
FBR_EXPORT void cblas_dporfs(int *info) {
    dporfs_(info);
}

/* dppcon */
/* Forward declaration */
extern void dppcon(int *info);
FBR_EXPORT void cblas_dppcon(int *info) {
    dppcon(info);
}

/* dppequ */
/* Forward declaration */
extern void dppequ(int *info);
FBR_EXPORT void cblas_dppequ(int *info) {
    dppequ(info);
}

/* dpprfs */
/* Forward declaration */
extern void dpprfs(int *info);
FBR_EXPORT void cblas_dpprfs(int *info) {
    dpprfs(info);
}

/* dpptrf */
/* Forward declaration */
extern void dpptrf(int *info);
FBR_EXPORT void cblas_dpptrf(int *info) {
    dpptrf(info);
}

/* dpptri */
/* Forward declaration */
extern void dpptri(int *info);
FBR_EXPORT void cblas_dpptri(int *info) {
    dpptri(info);
}

/* dpptrs */
/* Forward declaration */
extern void dpptrs(const char *uplo, const int *n, const int *nrhs, const double *ap, double *b, const int *ldb,
                   int *info);
FBR_EXPORT void cblas_dpptrs(char uplo, int n, int nrhs, const double *ap, double *b, int ldb, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    dpptrs(&_uplo, &_n, &_nrhs, ap, b, &_ldb, info);
}

/* dptcon */
/* Forward declaration */
extern void dptcon(int *info);
FBR_EXPORT void cblas_dptcon(int *info) {
    dptcon(info);
}

/* dptrfs */
/* Forward declaration */
extern void dptrfs(const char *uplo, const char *trans, const char *diag, const int *n, const int *nrhs,
                   const double *ap, const double *b, const int *ldb, double *x, const int *ldx, double *ferr,
                   double *berr, double *work, int *info);
FBR_EXPORT void cblas_dptrfs(char uplo, char trans, char diag, int n, int nrhs, const double *ap, const double *b,
                             int ldb, double *x, const int *ldx, double *ferr, double *berr, double *work, int *info) {
    char _uplo = uplo;
    char _trans = trans;
    char _diag = diag;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    dptrfs(&_uplo, &_trans, &_diag, &_n, &_nrhs, ap, b, &_ldb, x, ldx, ferr, berr, work, info);
}

/* dsbtrf */
/* Forward declaration */
extern void dsbtrf(int *info);
FBR_EXPORT void cblas_dsbtrf(int *info) {
    dsbtrf(info);
}

/* dspcon */
/* Forward declaration */
extern void dspcon(int *info);
FBR_EXPORT void cblas_dspcon(int *info) {
    dspcon(info);
}

/* dstedc */
/* Forward declaration */
extern void dstedc(const char *compz, const int *n, double *d, double *e, double *z, const int *ldz, double *work,
                   const int *lwork, int *iwork, const int *liwork, int *info);
FBR_EXPORT void cblas_dstedc(char compz, int n, double *d, double *e, double *z, int ldz, double *work, int lwork,
                             int *iwork, int liwork, int *info) {
    char _compz = compz;
    int _n = n;
    int _ldz = ldz;
    int _lwork = lwork;
    int _liwork = liwork;
    dstedc(&_compz, &_n, d, e, z, &_ldz, work, &_lwork, iwork, &_liwork, info);
}

/* dstegr */
/* Forward declaration */
extern void dstegr(int *info);
FBR_EXPORT void cblas_dstegr(int *info) {
    dstegr(info);
}

/* dsteqr */
/* Forward declaration */
extern void dsteqr(void);
FBR_EXPORT void cblas_dsteqr(void) {
    dsteqr();
}

/* dsterf */
/* Forward declaration */
extern void dsterf(const int *n, double *d, double *e, int *info);
FBR_EXPORT void cblas_dsterf(int n, double *d, double *e, int *info) {
    int _n = n;
    dsterf(&_n, d, e, info);
}

/* dstevd */
/* Forward declaration */
extern void dstevd(void);
FBR_EXPORT void cblas_dstevd(void) {
    dstevd();
}

/* dstevr */
/* Forward declaration */
extern void dstevr(int *info);
FBR_EXPORT void cblas_dstevr(int *info) {
    dstevr(info);
}

/* dstevx */
/* Forward declaration */
extern void dstevx(void);
FBR_EXPORT void cblas_dstevx(void) {
    dstevx();
}

/* dsycon */
/* Forward declaration */
extern void dsycon(int *info);
FBR_EXPORT void cblas_dsycon(int *info) {
    dsycon(info);
}

/* dsygst */
/* Forward declaration */
extern void dsygst(int *info);
FBR_EXPORT void cblas_dsygst(int *info) {
    dsygst(info);
}

/* dsytrf_rook */
/* Forward declaration */
extern void dsytrf_rook(const char *uplo, const int *n, double *a, const int *lda, int *ipiv, double *work,
                        const int *lwork, int *info);
FBR_EXPORT void cblas_dsytrf_rook(char uplo, int n, double *a, int lda, int *ipiv, double *work, int lwork, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    int _lwork = lwork;
    dsytrf_rook(&_uplo, &_n, a, &_lda, ipiv, work, &_lwork, info);
}

/* dtbcon */
/* Forward declaration */
extern void dtbcon(int *info);
FBR_EXPORT void cblas_dtbcon(int *info) {
    dtbcon(info);
}

/* dtbrfs */
/* Forward declaration */
extern void dtbrfs(int *info);
FBR_EXPORT void cblas_dtbrfs(int *info) {
    dtbrfs(info);
}

/* dtbtrs */
/* Forward declaration */
extern void dtbtrs(int *info);
FBR_EXPORT void cblas_dtbtrs(int *info) {
    dtbtrs(info);
}

/* dtgevc */
/* Forward declaration */
extern void dtgevc(int *info);
FBR_EXPORT void cblas_dtgevc(int *info) {
    dtgevc(info);
}

/* dtgexc */
/* Forward declaration */
extern void dtgexc(int *info);
FBR_EXPORT void cblas_dtgexc(int *info) {
    dtgexc(info);
}

/* dtgsen */
/* Forward declaration */
extern void dtgsen(int *info);
FBR_EXPORT void cblas_dtgsen(int *info) {
    dtgsen(info);
}

/* dtgsja */
/* Forward declaration */
extern void dtgsja(int *info);
FBR_EXPORT void cblas_dtgsja(int *info) {
    dtgsja(info);
}

/* dtgsna */
/* Forward declaration */
extern void dtgsna(int *info);
FBR_EXPORT void cblas_dtgsna(int *info) {
    dtgsna(info);
}

/* dtgsy2 */
/* Forward declaration */
extern void dtgsy2(int *info);
FBR_EXPORT void cblas_dtgsy2(int *info) {
    dtgsy2(info);
}

/* dtgsyl */
/* Forward declaration */
extern void dtgsyl(int *info);
FBR_EXPORT void cblas_dtgsyl(int *info) {
    dtgsyl(info);
}

/* dtpcon */
/* Forward declaration */
extern void dtpcon(int *info);
FBR_EXPORT void cblas_dtpcon(int *info) {
    dtpcon(info);
}

/* dtprfs */
/* Forward declaration */
extern void dtprfs(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, double *ap, double *b,
                   int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *lwork, int *iwork,
                   int *info);
FBR_EXPORT void cblas_dtprfs(char uplo, char trans, char diag, int n, int nrhs, double *ap, double *b, int ldb,
                             double *x, int *ldx, double *ferr, double *berr, double *work, int lwork, int *iwork,
                             int *info) {
    char _uplo = uplo;
    char _trans = trans;
    char _diag = diag;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    int _lwork = lwork;
    dtprfs(&_uplo, &_trans, &_diag, &_n, &_nrhs, ap, b, &_ldb, x, ldx, ferr, berr, work, &_lwork, iwork, info);
}

/* dtptri */
/* Forward declaration */
extern void dtptri(int *info);
FBR_EXPORT void cblas_dtptri(int *info) {
    dtptri(info);
}

/* dtptrs */
/* Forward declaration */
extern void dtptrs(int *info);
FBR_EXPORT void cblas_dtptrs(int *info) {
    dtptrs(info);
}

/* dtrcon */
/* Forward declaration */
extern void dtrcon(int *info);
FBR_EXPORT void cblas_dtrcon(int *info) {
    dtrcon(info);
}

/* dtrrfs */
/* Forward declaration */
extern void dtrrfs(int *info);
FBR_EXPORT void cblas_dtrrfs(int *info) {
    dtrrfs(info);
}

/* dtzrzf */
/* Forward declaration */
extern void dtzrzf(int *info);
FBR_EXPORT void cblas_dtzrzf(int *info) {
    dtzrzf(info);
}

/* sbdsdc */
/* Forward declaration */
extern void sbdsdc(int *info);
FBR_EXPORT void cblas_sbdsdc(int *info) {
    sbdsdc(info);
}

/* sgbequ */
/* Forward declaration */
extern void sgbequ(int *info);
FBR_EXPORT void cblas_sgbequ(int *info) {
    sgbequ(info);
}

/* sgebak */
/* Forward declaration */
extern void sgebak(int *info);
FBR_EXPORT void cblas_sgebak(int *info) {
    sgebak(info);
}

/* sgebal */
/* Forward declaration */
extern void sgebal(int *info);
FBR_EXPORT void cblas_sgebal(int *info) {
    sgebal(info);
}

/* sgebd2 */
/* Forward declaration */
extern void sgebd2(int *info);
FBR_EXPORT void cblas_sgebd2(int *info) {
    sgebd2(info);
}

/* sgecon */
/* Forward declaration */
extern void sgecon(int *info);
FBR_EXPORT void cblas_sgecon(int *info) {
    sgecon(info);
}

/* sgeesx */
/* Forward declaration */
extern void sgeesx(void);
FBR_EXPORT void cblas_sgeesx(void) {
    sgeesx();
}

/* sgeevx */
/* Forward declaration */
extern void sgeevx(void);
FBR_EXPORT void cblas_sgeevx(void) {
    sgeevx();
}

/* sgehd2 */
/* Forward declaration */
extern void sgehd2(int *info);
FBR_EXPORT void cblas_sgehd2(int *info) {
    sgehd2(info);
}

/* sgelq2 */
/* Forward declaration */
extern void sgelq2(int *info);
FBR_EXPORT void cblas_sgelq2(int *info) {
    sgelq2(info);
}

/* sgeql2 */
/* Forward declaration */
extern void sgeql2(int *info);
FBR_EXPORT void cblas_sgeql2(int *info) {
    sgeql2(info);
}

/* sgeqlf */
/* Forward declaration */
extern void sgeqlf(int *m, int *n, float *A, int *lda, float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void cblas_sgeqlf(int m, int n, float *A, int lda, float *tau, float *work, int lwork, int *info) {
    int _m = m;
    int _n = n;
    int _lda = lda;
    int _lwork = lwork;
    sgeqlf(&_m, &_n, A, &_lda, tau, work, &_lwork, info);
}

/* sgerq2 */
/* Forward declaration */
extern void sgerq2(int *info);
FBR_EXPORT void cblas_sgerq2(int *info) {
    sgerq2(info);
}

/* sggesx */
/* Forward declaration */
extern void sggesx_();
FBR_EXPORT void cblas_sggesx(void) {
    sggesx_();
}

/* sggev — stub (sggev_ not yet implemented) */
FBR_EXPORT void cblas_sggev(char jobvl, char jobvr, int n, float *a, int lda, float *b, int ldb, float *alphar,
                            float *alphai, float *beta, float *vl, int ldvl, float *vr, int ldvr, float *work,
                            int lwork, int *info) {
    (void)jobvl;
    (void)jobvr;
    (void)n;
    (void)a;
    (void)lda;
    (void)b;
    (void)ldb;
    (void)alphar;
    (void)alphai;
    (void)beta;
    (void)vl;
    (void)ldvl;
    (void)vr;
    (void)ldvr;
    (void)work;
    (void)lwork;
    if (info)
        *info = -999;
}

/* sggevx */
/* Forward declaration */
extern void sggevx_();
FBR_EXPORT void cblas_sggevx(void) {
    sggevx_();
}

/* sgghrd */
/* Forward declaration */
extern void sgghrd(int *info);
FBR_EXPORT void cblas_sgghrd(int *info) {
    sgghrd(info);
}

/* sgtsv */
extern void sgtsv_(int *n, int *nrhs, float *dl, float *d, float *du, float *b, int *ldb, int *info);
FBR_EXPORT void cblas_sgtsv(int n, int nrhs, float *dl, float *d, float *du, float *b, int ldb, int *info) {
    int _n = n, _nrhs = nrhs, _ldb = ldb;
    sgtsv_(&_n, &_nrhs, dl, d, du, b, &_ldb, info);
}

/* sgttrf */
/* Forward declaration */
extern void sgttrf(const int *n, float *dl, float *d, float *du, float *du2, int *ipiv, int *info);
FBR_EXPORT void cblas_sgttrf(int n, float *dl, float *d, float *du, float *du2, int *ipiv, int *info) {
    int _n = n;
    sgttrf(&_n, dl, d, du, du2, ipiv, info);
}

/* sgttrs */
/* Forward declaration */
extern void sgttrs(const char *trans, const int *n, const int *nrhs, float *dl, float *d, float *du, float *du2,
                   const int *ipiv, float *B, const int *ldb, int *info);
FBR_EXPORT void cblas_sgttrs(char trans, int n, int nrhs, float *dl, float *d, float *du, float *du2, const int *ipiv,
                             float *B, int ldb, int *info) {
    char _trans = trans;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    sgttrs(&_trans, &_n, &_nrhs, dl, d, du, du2, ipiv, B, &_ldb, info);
}

/* slabrd */
/* Forward declaration */
extern void slabrd(int *info);
FBR_EXPORT void cblas_slabrd(int *info) {
    slabrd(info);
}

/* slaed5 */
/* Forward declaration */
extern void slaed5(int *i, float *d, float *z, float *delta, float *rho, float *dlam);
FBR_EXPORT void cblas_slaed5(int i, float *d, float *z, float *delta, float *rho, float *dlam) {
    int _i = i;
    slaed5(&_i, d, z, delta, rho, dlam);
}

/* slaed6 */
/* Forward declaration */
extern void slaed6(int *kniter, int *orgati, float *rho, float *d, float *z, float *finit, float *tau, int *info);
FBR_EXPORT void cblas_slaed6(int *kniter, int *orgati, float *rho, float *d, float *z, float *finit, float *tau,
                             int *info) {
    slaed6(kniter, orgati, rho, d, z, finit, tau, info);
}

/* slahqr */
/* Forward declaration */
extern void slahqr(char *job, char *compz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *wr, float *wi,
                   int *iloz, int *ihiz, float *z, int *ldz, int *info);
FBR_EXPORT void cblas_slahqr(char job, char compz, int n, int ilo, int ihi, float *h, int ldh, float *wr, float *wi,
                             int *iloz, int *ihiz, float *z, int ldz, int *info) {
    char _job = job;
    char _compz = compz;
    int _n = n;
    int _ilo = ilo;
    int _ihi = ihi;
    int _ldh = ldh;
    int _ldz = ldz;
    slahqr(&_job, &_compz, &_n, &_ilo, &_ihi, h, &_ldh, wr, wi, iloz, ihiz, z, &_ldz, info);
}

/* slanhs */
/* Forward declaration */
extern void slanhs(const char *norm, int *n, float *a, int *lda, float *work, float *result);
FBR_EXPORT void cblas_slanhs(char norm, int n, float *a, int lda, float *work, float *result) {
    char _norm = norm;
    int _n = n;
    int _lda = lda;
    slanhs(&_norm, &_n, a, &_lda, work, result);
}

/* slarrf */
/* Forward declaration */
extern void slarrf(void);
FBR_EXPORT void cblas_slarrf(void) {
    slarrf();
}

/* slartv */
/* Forward declaration */
extern void slartv(const int *n, float *x, const int *incx, float *y, const int *incy, const float *c, const int *incc,
                   const float *s, const int *incs);
FBR_EXPORT void cblas_slartv(int n, float *x, int incx, float *y, int incy, const float *c, const int *incc,
                             const float *s, const int *incs) {
    int _n = n;
    int _incx = incx;
    int _incy = incy;
    slartv(&_n, x, &_incx, y, &_incy, c, incc, s, incs);
}

/* slasd0 */
/* Forward declaration */
extern void slasd0(const int *n, const int *sqre, float *d, const float *e, float *u, const int *ldu, float *vt,
                   const int *ldvt, const int *smlsiz, int *iwork, float *work, int *info);
FBR_EXPORT void cblas_slasd0(int n, const int *sqre, float *d, const float *e, float *u, int ldu, float *vt, int ldvt,
                             const int *smlsiz, int *iwork, float *work, int *info) {
    int _n = n;
    int _ldu = ldu;
    int _ldvt = ldvt;
    slasd0(&_n, sqre, d, e, u, &_ldu, vt, &_ldvt, smlsiz, iwork, work, info);
}

/* slasd1 */
/* Forward declaration */
extern void slasd1(int *nl, int *nr, int *sqre, float *d, float *alpha, float *beta, float *u, int *ldu, float *vt,
                   int *ldvt, int *idxq, int *iwork, float *work, int *info);
FBR_EXPORT void cblas_slasd1(int *nl, int *nr, int *sqre, float *d, float alpha, float beta, float *u, int ldu,
                             float *vt, int ldvt, int *idxq, int *iwork, float *work, int *info) {
    float _alpha = alpha;
    float _beta = beta;
    int _ldu = ldu;
    int _ldvt = ldvt;
    slasd1(nl, nr, sqre, d, &_alpha, &_beta, u, &_ldu, vt, &_ldvt, idxq, iwork, work, info);
}

/* slasd2 */
/* Forward declaration */
extern void slasd2(const int *nl, const int *nr, const int *sqre, int *k, float *d, float *z, float *alpha, float *beta,
                   float *u, const int *ldu, float *vt, const int *ldvt, float *dsigma, float *u2, const int *ldu2,
                   float *vt2, const int *ldvt2, int *idxp, int *idx, int *idxc, int *idxq, int *coltyp, int *info);
FBR_EXPORT void cblas_slasd2(const int *nl, const int *nr, const int *sqre, int k, float *d, float *z, float alpha,
                             float beta, float *u, int ldu, float *vt, int ldvt, float *dsigma, float *u2, int ldu2,
                             float *vt2, int ldvt2, int *idxp, int *idx, int *idxc, int *idxq, int *coltyp, int *info) {
    int _k = k;
    float _alpha = alpha;
    float _beta = beta;
    int _ldu = ldu;
    int _ldvt = ldvt;
    int _ldu2 = ldu2;
    int _ldvt2 = ldvt2;
    slasd2(nl, nr, sqre, &_k, d, z, &_alpha, &_beta, u, &_ldu, vt, &_ldvt, dsigma, u2, &_ldu2, vt2, &_ldvt2, idxp, idx,
           idxc, idxq, coltyp, info);
}

/* slasd3 */
/* Forward declaration */
extern void slasd3(const int *nl, const int *nr, const int *sqre, const int *k, float *d, float *q, const int *ldq,
                   float *dsigma, float *u, const int *ldu, float *u2, const int *ldu2, float *vt, const int *ldvt,
                   float *vt2, const int *ldvt2, int *idxc, int *ctypes, float *z, int *info);
FBR_EXPORT void cblas_slasd3(const int *nl, const int *nr, const int *sqre, int k, float *d, float *q, int ldq,
                             float *dsigma, float *u, int ldu, float *u2, int ldu2, float *vt, int ldvt, float *vt2,
                             int ldvt2, int *idxc, int *ctypes, float *z, int *info) {
    int _k = k;
    int _ldq = ldq;
    int _ldu = ldu;
    int _ldu2 = ldu2;
    int _ldvt = ldvt;
    int _ldvt2 = ldvt2;
    slasd3(nl, nr, sqre, &_k, d, q, &_ldq, dsigma, u, &_ldu, u2, &_ldu2, vt, &_ldvt, vt2, &_ldvt2, idxc, ctypes, z,
           info);
}

/* slasd4 */
/* Forward declaration */
extern void slasd4(int *n, float *d, float *z, float *delta, float *rho, float *sigma, float *work, int *info);
FBR_EXPORT void cblas_slasd4(int n, float *d, float *z, float *delta, float *rho, float sigma, float *work, int *info) {
    int _n = n;
    float _sigma = sigma;
    slasd4(&_n, d, z, delta, rho, &_sigma, work, info);
}

/* slasda */
/* Forward declaration */
extern void slasda(int *icompq, int *smlsiz, int *n, int *sqre, float *d, float *e, float *u, int *ldu, float *vt,
                   int *ldvt, int *k, float *difl, float *difr, float *z, float *zw, float *work, int *iwork,
                   int *info);
FBR_EXPORT void cblas_slasda(int *icompq, int *smlsiz, int n, int *sqre, float *d, float *e, float *u, int ldu,
                             float *vt, int ldvt, int k, float *difl, float *difr, float *z, float *zw, float *work,
                             int *iwork, int *info) {
    int _n = n;
    int _ldu = ldu;
    int _ldvt = ldvt;
    int _k = k;
    slasda(icompq, smlsiz, &_n, sqre, d, e, u, &_ldu, vt, &_ldvt, &_k, difl, difr, z, zw, work, iwork, info);
}

/* slasdq */
/* Forward declaration */
extern void slasdq(const char *uplo, int *sqre, int *n, int *ncvt, int *nru, int *ncc, float *d, float *e, float *vt,
                   int *ldvt, float *u, int *ldu, float *c, int *ldc, float *work, int *info);
FBR_EXPORT void cblas_slasdq(char uplo, int *sqre, int n, int *ncvt, int *nru, int *ncc, float *d, float *e, float *vt,
                             int ldvt, float *u, int ldu, float *c, int ldc, float *work, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _ldvt = ldvt;
    int _ldu = ldu;
    int _ldc = ldc;
    slasdq(&_uplo, sqre, &_n, ncvt, nru, ncc, d, e, vt, &_ldvt, u, &_ldu, c, &_ldc, work, info);
}

/* slasdt */
/* Forward declaration */
extern void slasdt(int *n, int *lvl, int *lnode, int *inode, int *ndiml, int *ndimr, int *msub);
FBR_EXPORT void cblas_slasdt(int n, int *lvl, int *lnode, int *inode, int *ndiml, int *ndimr, int *msub) {
    int _n = n;
    slasdt(&_n, lvl, lnode, inode, ndiml, ndimr, msub);
}

/* slasq1 */
/* Forward declaration */
extern void slasq1(void);
FBR_EXPORT void cblas_slasq1(void) {
    slasq1();
}

/* slasq2 */
/* Forward declaration */
extern void slasq2(void);
FBR_EXPORT void cblas_slasq2(void) {
    slasq2();
}

/* slasq3 */
/* Forward declaration */
extern void slasq3(void);
FBR_EXPORT void cblas_slasq3(void) {
    slasq3();
}

/* slasr */
/* Forward declaration */
extern void slasr(const char *side, const char *pivot, const char *direct, const int *m, const int *n, const float *c,
                  const float *s, float *a, const int *lda);
FBR_EXPORT void cblas_slasr(char side, const char *pivot, char direct, int m, int n, const float *c, const float *s,
                            float *a, int lda) {
    char _side = side;
    char _direct = direct;
    int _m = m;
    int _n = n;
    int _lda = lda;
    slasr(&_side, pivot, &_direct, &_m, &_n, c, s, a, &_lda);
}

/* slasv2 */
/* Forward declaration */
extern void slasv2_(float *f, float *g, float *h, float *ssmin, float *ssmax,
                    float *snr, float *csr, float *sn, float *cs);
FBR_EXPORT void cblas_slasv2(float f, float g, float h, float *ssmin, float *ssmax,
                              float *snr, float *csr, float *sn, float *cs) {
    slasv2_(&f, &g, &h, ssmin, ssmax, snr, csr, sn, cs);
}

/* sorg2l */
/* Forward declaration */
extern void sorg2l(int *info);
FBR_EXPORT void cblas_sorg2l(int *info) {
    sorg2l(info);
}

/* sorgbr */
/* Forward declaration */
extern void sorgbr(const char *vect, const int *m, const int *n, const int *k, float *a, const int *lda,
                   const float *tau, float *work, const int *lwork, int *info);
FBR_EXPORT void cblas_sorgbr(char vect, int m, int n, int k, float *a, int lda, const float *tau, float *work,
                             int lwork, int *info) {
    char _vect = vect;
    int _m = m;
    int _n = n;
    int _k = k;
    int _lda = lda;
    int _lwork = lwork;
    sorgbr(&_vect, &_m, &_n, &_k, a, &_lda, tau, work, &_lwork, info);
}

/* sorgl2 */
/* Forward declaration */
extern void sorgl2(int *info);
FBR_EXPORT void cblas_sorgl2(int *info) {
    sorgl2(info);
}

/* sorgql */
/* Forward declaration */
extern void sorgql(const int *m, const int *n, const int *k, float *A, const int *lda, const float *tau, float *work,
                   const int *lwork, int *info);
FBR_EXPORT void cblas_sorgql(int m, int n, int k, float *A, int lda, const float *tau, float *work, int lwork,
                             int *info) {
    int _m = m;
    int _n = n;
    int _k = k;
    int _lda = lda;
    int _lwork = lwork;
    sorgql(&_m, &_n, &_k, A, &_lda, tau, work, &_lwork, info);
}

/* sorgr2 */
/* Forward declaration */
extern void sorgr2(int *info);
FBR_EXPORT void cblas_sorgr2(int *info) {
    sorgr2(info);
}

/* sorgrq */
/* Forward declaration */
extern void sorgrq(const int *m, const int *n, const int *k, float *A, const int *lda, const float *tau, float *work,
                   const int *lwork, int *info);
FBR_EXPORT void cblas_sorgrq(int m, int n, int k, float *A, int lda, const float *tau, float *work, int lwork,
                             int *info) {
    int _m = m;
    int _n = n;
    int _k = k;
    int _lda = lda;
    int _lwork = lwork;
    sorgrq(&_m, &_n, &_k, A, &_lda, tau, work, &_lwork, info);
}

/* sormlq */
/* Forward declaration */
extern void sormlq(const char *side, const char *trans, const int *m, const int *n, const int *k, const float *A,
                   const int *lda, const float *tau, float *C, const int *ldc, float *work, const int *lwork,
                   int *info);
FBR_EXPORT void cblas_sormlq(char side, char trans, int m, int n, int k, const float *A, int lda, const float *tau,
                             float *C, int ldc, float *work, int lwork, int *info) {
    char _side = side;
    char _trans = trans;
    int _m = m;
    int _n = n;
    int _k = k;
    int _lda = lda;
    int _ldc = ldc;
    int _lwork = lwork;
    sormlq(&_side, &_trans, &_m, &_n, &_k, A, &_lda, tau, C, &_ldc, work, &_lwork, info);
}

/* sormql */
/* Forward declaration */
extern void sormql(const char *side, const char *trans, const int *m, const int *n, const int *k, const float *A,
                   const int *lda, const float *tau, float *C, const int *ldc, float *work, const int *lwork,
                   int *info);
FBR_EXPORT void cblas_sormql(char side, char trans, int m, int n, int k, const float *A, int lda, const float *tau,
                             float *C, int ldc, float *work, int lwork, int *info) {
    char _side = side;
    char _trans = trans;
    int _m = m;
    int _n = n;
    int _k = k;
    int _lda = lda;
    int _ldc = ldc;
    int _lwork = lwork;
    sormql(&_side, &_trans, &_m, &_n, &_k, A, &_lda, tau, C, &_ldc, work, &_lwork, info);
}

/* sormr3 */
/* Forward declaration */
extern void sormr3(int *info);
FBR_EXPORT void cblas_sormr3(int *info) {
    sormr3(info);
}

/* sormrq */
/* Forward declaration */
extern void sormrq(const char *side, const char *trans, const int *m, const int *n, const int *k, const float *A,
                   const int *lda, const float *tau, float *C, const int *ldc, float *work, const int *lwork,
                   int *info);
FBR_EXPORT void cblas_sormrq(char side, char trans, int m, int n, int k, const float *A, int lda, const float *tau,
                             float *C, int ldc, float *work, int lwork, int *info) {
    char _side = side;
    char _trans = trans;
    int _m = m;
    int _n = n;
    int _k = k;
    int _lda = lda;
    int _ldc = ldc;
    int _lwork = lwork;
    sormrq(&_side, &_trans, &_m, &_n, &_k, A, &_lda, tau, C, &_ldc, work, &_lwork, info);
}

/* sormrz */
/* Forward declaration */
extern void sormrz(int *info);
FBR_EXPORT void cblas_sormrz(int *info) {
    sormrz(info);
}

/* spbcon */
/* Forward declaration */
extern void spbcon(int *info);
FBR_EXPORT void cblas_spbcon(int *info) {
    spbcon(info);
}

/* spbequ */
/* Forward declaration */
extern void spbequ(int *info);
FBR_EXPORT void cblas_spbequ(int *info) {
    spbequ(info);
}

/* spbrfs */
/* Forward declaration */
extern void spbrfs(int *info);
FBR_EXPORT void cblas_spbrfs(int *info) {
    spbrfs(info);
}

/* spbtrf */
/* Forward declaration */
extern void spbtrf(int *info);
FBR_EXPORT void cblas_spbtrf(int *info) {
    spbtrf(info);
}

/* spbtrs */
/* Forward declaration */
extern void spbtrs(const char *uplo, const int *n, const int *kd, const int *nrhs, const float *ab, const int *ldab,
                   float *b, const int *ldb, int *info);
FBR_EXPORT void cblas_spbtrs(char uplo, int n, int kd, int nrhs, const float *ab, int ldab, float *b, int ldb,
                             int *info) {
    char _uplo = uplo;
    int _n = n;
    int _kd = kd;
    int _nrhs = nrhs;
    int _ldab = ldab;
    int _ldb = ldb;
    spbtrs(&_uplo, &_n, &_kd, &_nrhs, ab, &_ldab, b, &_ldb, info);
}

/* spocon */
/* Forward declaration */
extern void spocon(int *info);
FBR_EXPORT void cblas_spocon(int *info) {
    spocon(info);
}

/* spoequ */
/* Forward declaration */
extern void spoequ(const int *n, const float *A, const int *lda, float *s, float *scond, float *amax, int *info);
FBR_EXPORT void cblas_spoequ(int n, const float *A, int lda, float *s, float *scond, float *amax, int *info) {
    int _n = n;
    int _lda = lda;
    spoequ(&_n, A, &_lda, s, scond, amax, info);
}

/* sporfs */
/* Forward declaration */
extern void sporfs(int *info);
FBR_EXPORT void cblas_sporfs(int *info) {
    sporfs(info);
}

/* sppcon */
/* Forward declaration */
extern void sppcon(int *info);
FBR_EXPORT void cblas_sppcon(int *info) {
    sppcon(info);
}

/* sppequ */
/* Forward declaration */
extern void sppequ(int *info);
FBR_EXPORT void cblas_sppequ(int *info) {
    sppequ(info);
}

/* spprfs */
/* Forward declaration */
extern void spprfs(int *info);
FBR_EXPORT void cblas_spprfs(int *info) {
    spprfs(info);
}

/* spptrf */
/* Forward declaration */
extern void spptrf(int *info);
FBR_EXPORT void cblas_spptrf(int *info) {
    spptrf(info);
}

/* spptri */
/* Forward declaration */
extern void spptri(int *info);
FBR_EXPORT void cblas_spptri(int *info) {
    spptri(info);
}

/* spptrs */
/* Forward declaration */
extern void spptrs(const char *uplo, const int *n, const int *nrhs, const float *ap, float *b, const int *ldb,
                   int *info);
FBR_EXPORT void cblas_spptrs(char uplo, int n, int nrhs, const float *ap, float *b, int ldb, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    spptrs(&_uplo, &_n, &_nrhs, ap, b, &_ldb, info);
}

/* sptcon */
/* Forward declaration */
extern void sptcon(int *info);
FBR_EXPORT void cblas_sptcon(int *info) {
    sptcon(info);
}

/* spteqr */
/* Forward declaration */
extern void spteqr(int *info);
FBR_EXPORT void cblas_spteqr(int *info) {
    spteqr(info);
}

/* ssbtrf */
/* Forward declaration */
extern void ssbtrf(int *info);
FBR_EXPORT void cblas_ssbtrf(int *info) {
    ssbtrf(info);
}

/* sspcon */
/* Forward declaration */
extern void sspcon(int *info);
FBR_EXPORT void cblas_sspcon(int *info) {
    sspcon(info);
}

/* ssprfs */
/* Forward declaration */
extern void ssprfs(int *info);
FBR_EXPORT void cblas_ssprfs(int *info) {
    ssprfs(info);
}

/* sstedc */
/* Forward declaration */
extern void sstedc(const char *compz, const int *n, float *d, float *e, float *z, const int *ldz, float *work,
                   const int *lwork, int *iwork, const int *liwork, int *info);
FBR_EXPORT void cblas_sstedc(char compz, int n, float *d, float *e, float *z, int ldz, float *work, int lwork,
                             int *iwork, int liwork, int *info) {
    char _compz = compz;
    int _n = n;
    int _ldz = ldz;
    int _lwork = lwork;
    int _liwork = liwork;
    sstedc(&_compz, &_n, d, e, z, &_ldz, work, &_lwork, iwork, &_liwork, info);
}

/* sstegr */
/* Forward declaration */
extern void sstegr(int *info);
FBR_EXPORT void cblas_sstegr(int *info) {
    sstegr(info);
}

/* ssteqr */
/* Forward declaration */
extern void ssteqr(void);
FBR_EXPORT void cblas_ssteqr(void) {
    ssteqr();
}

/* ssterf */
/* Forward declaration */
extern void ssterf(const int *n, float *d, float *e, int *info);
FBR_EXPORT void cblas_ssterf(int n, float *d, float *e, int *info) {
    int _n = n;
    ssterf(&_n, d, e, info);
}

/* sstevd */
/* Forward declaration */
extern void sstevd(void);
FBR_EXPORT void cblas_sstevd(void) {
    sstevd();
}

/* sstevr */
/* Forward declaration */
extern void sstevr(int *info);
FBR_EXPORT void cblas_sstevr(int *info) {
    sstevr(info);
}

/* sstevx */
/* Forward declaration */
extern void sstevx(void);
FBR_EXPORT void cblas_sstevx(void) {
    sstevx();
}

/* ssycon */
/* Forward declaration */
extern void ssycon(int *info);
FBR_EXPORT void cblas_ssycon(int *info) {
    ssycon(info);
}

/* ssygst */
/* Forward declaration */
extern void ssygst(int *info);
FBR_EXPORT void cblas_ssygst(int *info) {
    ssygst(info);
}

/* ssyrfs */
/* Forward declaration */
extern void ssyrfs(int *info);
FBR_EXPORT void cblas_ssyrfs(int *info) {
    ssyrfs(info);
}

/* ssytrf_aa */
/* Forward declaration */
extern void ssytrf_aa(const char *uplo, const int *n, float *a, const int *lda, int *ipiv, float *work,
                      const int *lwork, int *info);
FBR_EXPORT void cblas_ssytrf_aa(char uplo, int n, float *a, int lda, int *ipiv, float *work, int lwork, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    int _lwork = lwork;
    ssytrf_aa(&_uplo, &_n, a, &_lda, ipiv, work, &_lwork, info);
}

/* ssytrf_rook */
/* Forward declaration */
extern void ssytrf_rook(const char *uplo, const int *n, float *a, const int *lda, int *ipiv, float *work,
                        const int *lwork, int *info);
FBR_EXPORT void cblas_ssytrf_rook(char uplo, int n, float *a, int lda, int *ipiv, float *work, int lwork, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _lda = lda;
    int _lwork = lwork;
    ssytrf_rook(&_uplo, &_n, a, &_lda, ipiv, work, &_lwork, info);
}

/* stbcon */
/* Forward declaration */
extern void stbcon(int *info);
FBR_EXPORT void cblas_stbcon(int *info) {
    stbcon(info);
}

/* stbrfs */
/* Forward declaration */
extern void stbrfs(int *info);
FBR_EXPORT void cblas_stbrfs(int *info) {
    stbrfs(info);
}

/* stbtrs */
/* Forward declaration */
extern void stbtrs(int *info);
FBR_EXPORT void cblas_stbtrs(int *info) {
    stbtrs(info);
}

/* stgevc */
/* Forward declaration */
extern void stgevc(int *info);
FBR_EXPORT void cblas_stgevc(int *info) {
    stgevc(info);
}

/* stgexc */
/* Forward declaration */
extern void stgexc(int *info);
FBR_EXPORT void cblas_stgexc(int *info) {
    stgexc(info);
}

/* stgsen */
/* Forward declaration */
extern void stgsen(int *info);
FBR_EXPORT void cblas_stgsen(int *info) {
    stgsen(info);
}

/* stgsja */
/* Forward declaration */
extern void stgsja(int *info);
FBR_EXPORT void cblas_stgsja(int *info) {
    stgsja(info);
}

/* stgsna */
/* Forward declaration */
extern void stgsna(int *info);
FBR_EXPORT void cblas_stgsna(int *info) {
    stgsna(info);
}

/* stgsy2 */
/* Forward declaration */
extern void stgsy2(int *info);
FBR_EXPORT void cblas_stgsy2(int *info) {
    stgsy2(info);
}

/* stgsyl */
/* Forward declaration */
extern void stgsyl(int *info);
FBR_EXPORT void cblas_stgsyl(int *info) {
    stgsyl(info);
}

/* stpcon */
/* Forward declaration */
extern void stpcon(int *info);
FBR_EXPORT void cblas_stpcon(int *info) {
    stpcon(info);
}

/* stprfs */
/* Forward declaration */
extern void stprfs(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, float *ap, float *b,
                   int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *lwork, int *iwork,
                   int *info);
FBR_EXPORT void cblas_stprfs(char uplo, char trans, char diag, int n, int nrhs, float *ap, float *b, int ldb, float *x,
                             int *ldx, float *ferr, float *berr, float *work, int lwork, int *iwork, int *info) {
    char _uplo = uplo;
    char _trans = trans;
    char _diag = diag;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    int _lwork = lwork;
    stprfs(&_uplo, &_trans, &_diag, &_n, &_nrhs, ap, b, &_ldb, x, ldx, ferr, berr, work, &_lwork, iwork, info);
}

/* stptri */
/* Forward declaration */
extern void stptri(int *info);
FBR_EXPORT void cblas_stptri(int *info) {
    stptri(info);
}

/* stptrs */
/* Forward declaration */
extern void stptrs(int *info);
FBR_EXPORT void cblas_stptrs(int *info) {
    stptrs(info);
}

/* strcon */
/* Forward declaration */
extern void strcon(int *info);
FBR_EXPORT void cblas_strcon(int *info) {
    strcon(info);
}

/* strrfs */
/* Forward declaration */
extern void strrfs(int *info);
FBR_EXPORT void cblas_strrfs(int *info) {
    strrfs(info);
}

/* stzrzf */
/* Forward declaration */
extern void stzrzf(int *info);
FBR_EXPORT void cblas_stzrzf(int *info) {
    stzrzf(info);
}

/* zbdsqr */
/* Forward declaration */
extern void zbdsqr(int *info);
FBR_EXPORT void cblas_zbdsqr(int *info) {
    zbdsqr(info);
}

/* zgbcon */
/* Forward declaration */
extern void zgbcon(int *info);
FBR_EXPORT void cblas_zgbcon(int *info) {
    zgbcon(info);
}

/* zgbequ */
/* Forward declaration */
extern void zgbequ(int *info);
FBR_EXPORT void cblas_zgbequ(int *info) {
    zgbequ(info);
}

/* zgbrfs */
/* Forward declaration */
extern void zgbrfs(int *info);
FBR_EXPORT void cblas_zgbrfs(int *info) {
    zgbrfs(info);
}

/* zgbtrs */
/* Forward declaration */
extern void zgbtrs(int *info);
FBR_EXPORT void cblas_zgbtrs(int *info) {
    zgbtrs(info);
}

/* zgebak */
/* Forward declaration */
extern void zgebak(int *info);
FBR_EXPORT void cblas_zgebak(int *info) {
    zgebak(info);
}

/* zgebal */
/* Forward declaration */
extern void zgebal(int *info);
FBR_EXPORT void cblas_zgebal(int *info) {
    zgebal(info);
}

/* zgebd2 */
/* Forward declaration */
extern void zgebd2(int *info);
FBR_EXPORT void cblas_zgebd2(int *info) {
    zgebd2(info);
}

/* zgecon */
/* Forward declaration */
extern void zgecon(int *info);
FBR_EXPORT void cblas_zgecon(int *info) {
    zgecon(info);
}

/* zgeequ */
/* Forward declaration */
extern void zgeequ(int *info);
FBR_EXPORT void cblas_zgeequ(int *info) {
    zgeequ(info);
}

/* zgehd2 */
/* Forward declaration */
extern void zgehd2(int *info);
FBR_EXPORT void cblas_zgehd2(int *info) {
    zgehd2(info);
}

/* zgelq2 */
/* Forward declaration */
extern void zgelq2(int *info);
FBR_EXPORT void cblas_zgelq2(int *info) {
    zgelq2(info);
}

/* zgeql2 */
/* Forward declaration */
extern void zgeql2(int *info);
FBR_EXPORT void cblas_zgeql2(int *info) {
    zgeql2(info);
}

/* zgeqlf */
/* Forward declaration */
extern void zgeqlf(int *info);
FBR_EXPORT void cblas_zgeqlf(int *info) {
    zgeqlf(info);
}

/* zgeqpf */
/* Forward declaration */
extern void zgeqpf(int *info);
FBR_EXPORT void cblas_zgeqpf(int *info) {
    zgeqpf(info);
}

/* zgerfs */
/* Forward declaration */
extern void zgerfs(int *info);
FBR_EXPORT void cblas_zgerfs(int *info) {
    zgerfs(info);
}

/* zgerq2 */
/* Forward declaration */
extern void zgerq2(int *info);
FBR_EXPORT void cblas_zgerq2(int *info) {
    zgerq2(info);
}

/* zgghrd */
/* Forward declaration */
extern void zgghrd(int *info);
FBR_EXPORT void cblas_zgghrd(int *info) {
    zgghrd(info);
}

/* zgtcon */
/* Forward declaration */
extern void zgtcon(int *info);
FBR_EXPORT void cblas_zgtcon(int *info) {
    zgtcon(info);
}

/* zgtrfs */
/* Forward declaration */
extern void zgtrfs(int *info);
FBR_EXPORT void cblas_zgtrfs(int *info) {
    zgtrfs(info);
}

/* zgttrf */
/* Forward declaration */
extern void zgttrf(int *info);
FBR_EXPORT void cblas_zgttrf(int *info) {
    zgttrf(info);
}

/* zgttrs */
/* Forward declaration */
extern void zgttrs(int *info);
FBR_EXPORT void cblas_zgttrs(int *info) {
    zgttrs(info);
}

/* zhbtrf */
/* Forward declaration */
extern void zhbtrf(int *info);
FBR_EXPORT void cblas_zhbtrf(int *info) {
    zhbtrf(info);
}

/* zhecon */
/* Forward declaration */
extern void zhecon(int *info);
FBR_EXPORT void cblas_zhecon(int *info) {
    zhecon(info);
}

/* zhegst */
/* Forward declaration */
extern void zhegst(int *info);
FBR_EXPORT void cblas_zhegst(int *info) {
    zhegst(info);
}

/* zherfs */
/* Forward declaration */
extern void zherfs(int *info);
FBR_EXPORT void cblas_zherfs(int *info) {
    zherfs(info);
}

/* zhetrf */
/* Forward declaration */
extern void zhetrf(int *info);
FBR_EXPORT void cblas_zhetrf(int *info) {
    zhetrf(info);
}

/* zhpcon */
/* Forward declaration */
extern void zhpcon(int *info);
FBR_EXPORT void cblas_zhpcon(int *info) {
    zhpcon(info);
}

/* zhptrf */
/* Forward declaration */
extern void zhptrf(int *info);
FBR_EXPORT void cblas_zhptrf(int *info) {
    zhptrf(info);
}

/* zhptri */
/* Forward declaration */
extern void zhptri(int *info);
FBR_EXPORT void cblas_zhptri(int *info) {
    zhptri(info);
}

/* zhptrs */
/* Forward declaration */
extern void zhptrs(int *info);
FBR_EXPORT void cblas_zhptrs(int *info) {
    zhptrs(info);
}

/* zlabrd */
/* Forward declaration */
extern void zlabrd(int *info);
FBR_EXPORT void cblas_zlabrd(int *info) {
    zlabrd(info);
}

/* zpbcon */
/* Forward declaration */
extern void zpbcon(int *info);
FBR_EXPORT void cblas_zpbcon(int *info) {
    zpbcon(info);
}

/* zpbequ */
/* Forward declaration */
extern void zpbequ(int *info);
FBR_EXPORT void cblas_zpbequ(int *info) {
    zpbequ(info);
}

/* zpbrfs */
/* Forward declaration */
extern void zpbrfs(int *info);
FBR_EXPORT void cblas_zpbrfs(int *info) {
    zpbrfs(info);
}

/* zpbtrf */
/* Forward declaration */
extern void zpbtrf(int *info);
FBR_EXPORT void cblas_zpbtrf(int *info) {
    zpbtrf(info);
}

/* zpbtrs */
/* Forward declaration */
extern void zpbtrs(const char *uplo, const int *n, const int *kd, const int *nrhs, const double _Complex *ab,
                   const int *ldab, double _Complex *b, const int *ldb, int *info);
FBR_EXPORT void cblas_zpbtrs(char uplo, int n, int kd, int nrhs, const double _Complex *ab, int ldab,
                             double _Complex *b, int ldb, int *info) {
    char _uplo = uplo;
    int _n = n;
    int _kd = kd;
    int _nrhs = nrhs;
    int _ldab = ldab;
    int _ldb = ldb;
    zpbtrs(&_uplo, &_n, &_kd, &_nrhs, ab, &_ldab, b, &_ldb, info);
}

/* zpocon */
/* Forward declaration */
extern void zpocon(int *info);
FBR_EXPORT void cblas_zpocon(int *info) {
    zpocon(info);
}

/* zpoequ */
/* Forward declaration */
extern void zpoequ(int *info);
FBR_EXPORT void cblas_zpoequ(int *info) {
    zpoequ(info);
}

/* zporfs */
/* Forward declaration */
extern void zporfs(int *info);
FBR_EXPORT void cblas_zporfs(int *info) {
    zporfs(info);
}

/* zppcon */
/* Forward declaration */
extern void zppcon(int *info);
FBR_EXPORT void cblas_zppcon(int *info) {
    zppcon(info);
}

/* zppequ */
/* Forward declaration */
extern void zppequ(int *info);
FBR_EXPORT void cblas_zppequ(int *info) {
    zppequ(info);
}

/* zpprfs */
/* Forward declaration */
extern void zpprfs(int *info);
FBR_EXPORT void cblas_zpprfs(int *info) {
    zpprfs(info);
}

/* zpptrf */
/* Forward declaration */
extern void zpptrf(int *info);
FBR_EXPORT void cblas_zpptrf(int *info) {
    zpptrf(info);
}

/* zpptri */
/* Forward declaration */
extern void zpptri(int *info);
FBR_EXPORT void cblas_zpptri(int *info) {
    zpptri(info);
}

/* zpptrs */
/* Forward declaration */
extern void zpptrs(const char *uplo, const int *n, const int *nrhs, const double _Complex *ap, double _Complex *b,
                   const int *ldb, int *info);
FBR_EXPORT void cblas_zpptrs(char uplo, int n, int nrhs, const double _Complex *ap, double _Complex *b, int ldb,
                             int *info) {
    char _uplo = uplo;
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    zpptrs(&_uplo, &_n, &_nrhs, ap, b, &_ldb, info);
}

/* zptcon */
/* Forward declaration */
extern void zptcon(int *info);
FBR_EXPORT void cblas_zptcon(int *info) {
    zptcon(info);
}

/* zptrfs */
/* Forward declaration */
extern void zptrfs(int *info);
FBR_EXPORT void cblas_zptrfs(int *info) {
    zptrfs(info);
}

/* zpttrf */
/* Forward declaration */
extern void zpttrf(int *info);
FBR_EXPORT void cblas_zpttrf(int *info) {
    zpttrf(info);
}

/* zpttrs */
/* Forward declaration */
extern void zpttrs(int *info);
FBR_EXPORT void cblas_zpttrs(int *info) {
    zpttrs(info);
}

/* zspcon */
/* Forward declaration */
extern void zspcon(int *info);
FBR_EXPORT void cblas_zspcon(int *info) {
    zspcon(info);
}

/* zsptrf */
/* Forward declaration */
extern void zsptrf(int *info);
FBR_EXPORT void cblas_zsptrf(int *info) {
    zsptrf(info);
}

/* zsptri */
/* Forward declaration */
extern void zsptri(int *info);
FBR_EXPORT void cblas_zsptri(int *info) {
    zsptri(info);
}

/* zsptrs */
/* Forward declaration */
extern void zsptrs(int *info);
FBR_EXPORT void cblas_zsptrs(int *info) {
    zsptrs(info);
}

/* zstedc */
/* Forward declaration */
extern void zstedc(int *info);
FBR_EXPORT void cblas_zstedc(int *info) {
    zstedc(info);
}

/* zstegr */
/* Forward declaration */
extern void zstegr(int *info);
FBR_EXPORT void cblas_zstegr(int *info) {
    zstegr(info);
}

/* zstein */
/* Forward declaration */
extern void zstein(int *info);
FBR_EXPORT void cblas_zstein(int *info) {
    zstein(info);
}

/* zsteqr */
/* Forward declaration */
extern void zsteqr(int *info);
FBR_EXPORT void cblas_zsteqr(int *info) {
    zsteqr(info);
}

/* zsycon */
/* Forward declaration */
extern void zsycon(int *info);
FBR_EXPORT void cblas_zsycon(int *info) {
    zsycon(info);
}

/* zsygst */
/* Forward declaration */
extern void zsygst(int *info);
FBR_EXPORT void cblas_zsygst(int *info) {
    zsygst(info);
}

/* zsyrfs */
/* Forward declaration */
extern void zsyrfs(int *info);
FBR_EXPORT void cblas_zsyrfs(int *info) {
    zsyrfs(info);
}

/* zsytrd */
/* Forward declaration */
extern void zsytrd(int *info);
FBR_EXPORT void cblas_zsytrd(int *info) {
    zsytrd(info);
}

/* zsytrf */
/* Forward declaration */
extern void zsytrf(int *info);
FBR_EXPORT void cblas_zsytrf(int *info) {
    zsytrf(info);
}

/* zsytri */
/* Forward declaration */
extern void zsytri(int *info);
FBR_EXPORT void cblas_zsytri(int *info) {
    zsytri(info);
}

/* zsytrs */
/* Forward declaration */
extern void zsytrs(int *info);
FBR_EXPORT void cblas_zsytrs(int *info) {
    zsytrs(info);
}

/* ztbcon */
/* Forward declaration */
extern void ztbcon(int *info);
FBR_EXPORT void cblas_ztbcon(int *info) {
    ztbcon(info);
}

/* ztbrfs */
/* Forward declaration */
extern void ztbrfs(int *info);
FBR_EXPORT void cblas_ztbrfs(int *info) {
    ztbrfs(info);
}

/* ztbtrs */
/* Forward declaration */
extern void ztbtrs(int *info);
FBR_EXPORT void cblas_ztbtrs(int *info) {
    ztbtrs(info);
}

/* ztgevc */
/* Forward declaration */
extern void ztgevc(int *info);
FBR_EXPORT void cblas_ztgevc(int *info) {
    ztgevc(info);
}

/* ztgexc */
/* Forward declaration */
extern void ztgexc(int *info);
FBR_EXPORT void cblas_ztgexc(int *info) {
    ztgexc(info);
}

/* ztgsen */
/* Forward declaration */
extern void ztgsen(int *info);
FBR_EXPORT void cblas_ztgsen(int *info) {
    ztgsen(info);
}

/* ztgsja */
/* Forward declaration */
extern void ztgsja(int *info);
FBR_EXPORT void cblas_ztgsja(int *info) {
    ztgsja(info);
}

/* ztgsna */
/* Forward declaration */
extern void ztgsna(int *info);
FBR_EXPORT void cblas_ztgsna(int *info) {
    ztgsna(info);
}

/* ztgsy2 */
/* Forward declaration */
extern void ztgsy2(int *info);
FBR_EXPORT void cblas_ztgsy2(int *info) {
    ztgsy2(info);
}

/* ztgsyl */
/* Forward declaration */
extern void ztgsyl(int *info);
FBR_EXPORT void cblas_ztgsyl(int *info) {
    ztgsyl(info);
}

/* ztpcon */
/* Forward declaration */
extern void ztpcon(int *info);
FBR_EXPORT void cblas_ztpcon(int *info) {
    ztpcon(info);
}

/* ztptri */
/* Forward declaration */
extern void ztptri(int *info);
FBR_EXPORT void cblas_ztptri(int *info) {
    ztptri(info);
}

/* ztptrs */
/* Forward declaration */
extern void ztptrs(int *info);
FBR_EXPORT void cblas_ztptrs(int *info) {
    ztptrs(info);
}

/* ztrcon */
/* Forward declaration */
extern void ztrcon(int *info);
FBR_EXPORT void cblas_ztrcon(int *info) {
    ztrcon(info);
}

/* ztrrfs */
/* Forward declaration */
extern void ztrrfs(int *info);
FBR_EXPORT void cblas_ztrrfs(int *info) {
    ztrrfs(info);
}

/* ztzrzf */
/* Forward declaration */
extern void ztzrzf(int *info);
FBR_EXPORT void cblas_ztzrzf(int *info) {
    ztzrzf(info);
}

/* zung2l */
/* Forward declaration */
extern void zung2l(int *info);
FBR_EXPORT void cblas_zung2l(int *info) {
    zung2l(info);
}

/* zungbr */
/* Forward declaration */
extern void zungbr(int *info);
FBR_EXPORT void cblas_zungbr(int *info) {
    zungbr(info);
}

/* zunghr */
/* Forward declaration */
extern void zunghr(int *info);
FBR_EXPORT void cblas_zunghr(int *info) {
    zunghr(info);
}

/* zungl2 */
/* Forward declaration */
extern void zungl2(int *info);
FBR_EXPORT void cblas_zungl2(int *info) {
    zungl2(info);
}

/* zunglq */
/* Forward declaration */
extern void zunglq(int *info);
FBR_EXPORT void cblas_zunglq(int *info) {
    zunglq(info);
}

/* zungql */
/* Forward declaration */
extern void zungql(int *info);
FBR_EXPORT void cblas_zungql(int *info) {
    zungql(info);
}

/* zungr2 */
/* Forward declaration */
extern void zungr2(int *info);
FBR_EXPORT void cblas_zungr2(int *info) {
    zungr2(info);
}

/* zungrq */
/* Forward declaration */
extern void zungrq(int *info);
FBR_EXPORT void cblas_zungrq(int *info) {
    zungrq(info);
}

/* zungtr */
/* Forward declaration */
extern void zungtr(int *info);
FBR_EXPORT void cblas_zungtr(int *info) {
    zungtr(info);
}

/* zunmlq */
/* Forward declaration */
extern void zunmlq(int *info);
FBR_EXPORT void cblas_zunmlq(int *info) {
    zunmlq(info);
}

/* zunmql */
/* Forward declaration */
extern void zunmql(int *info);
FBR_EXPORT void cblas_zunmql(int *info) {
    zunmql(info);
}

/* zunmr3 */
/* Forward declaration */
extern void zunmr3(int *info);
FBR_EXPORT void cblas_zunmr3(int *info) {
    zunmr3(info);
}

/* zunmrq */
/* Forward declaration */
extern void zunmrq(int *info);
FBR_EXPORT void cblas_zunmrq(int *info) {
    zunmrq(info);
}

/* zunmrz */
/* Forward declaration */
extern void zunmrz(int *info);
FBR_EXPORT void cblas_zunmrz(int *info) {
    zunmrz(info);
}

/* ===== Phase 6 additions: missing factorization and solver wrappers ===== */

/* ssytrf - Symmetric indefinite factorization (standard, single precision) */
/* Forward declaration */
extern void ssytrf_(char *uplo, int *n, float *a, int *lda,
                    int *ipiv, float *work, int *lwork, int *info);
FBR_EXPORT void cblas_ssytrf(char uplo, int n, float *a, int lda,
                              int *ipiv, float *work, int lwork, int *info) {
    int _n = n;
    int _lda = lda;
    int _lwork = lwork;
    ssytrf_(&uplo, &_n, a, &_lda, ipiv, work, &_lwork, info);
}

/* dsytrf - Symmetric indefinite factorization (standard, double precision) */
/* Forward declaration */
extern void dsytrf_(char *uplo, int *n, double *a, int *lda,
                    int *ipiv, double *work, int *lwork, int *info);
FBR_EXPORT void cblas_dsytrf(char uplo, int n, double *a, int lda,
                              int *ipiv, double *work, int lwork, int *info) {
    int _n = n;
    int _lda = lda;
    int _lwork = lwork;
    dsytrf_(&uplo, &_n, a, &_lda, ipiv, work, &_lwork, info);
}

/* spttrf - Positive definite tridiagonal factorization (single precision) */
/* Forward declaration */
extern void spttrf_(const int *n, float *d, float *e, int *info);
FBR_EXPORT void cblas_spttrf(int n, float *d, float *e, int *info) {
    int _n = n;
    spttrf_(&_n, d, e, info);
}

/* dpttrf - Positive definite tridiagonal factorization (double precision) */
/* Forward declaration */
extern void dpttrf_(const int *n, double *d, double *e, int *info);
FBR_EXPORT void cblas_dpttrf(int n, double *d, double *e, int *info) {
    int _n = n;
    dpttrf_(&_n, d, e, info);
}

/* spttrs - Solve positive definite tridiagonal system (single precision) */
/* Forward declaration */
extern void spttrs_(const int *n, const int *nrhs, const float *d, const float *e,
                    float *B, const int *ldb, int *info);
FBR_EXPORT void cblas_spttrs(int n, int nrhs, const float *d, const float *e,
                              float *B, int ldb, int *info) {
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    spttrs_(&_n, &_nrhs, d, e, B, &_ldb, info);
}

/* dpttrs - Solve positive definite tridiagonal system (double precision) */
/* Forward declaration */
extern void dpttrs_(const int *n, const int *nrhs, const double *d, const double *e,
                    double *B, const int *ldb, int *info);
FBR_EXPORT void cblas_dpttrs(int n, int nrhs, const double *d, const double *e,
                              double *B, int ldb, int *info) {
    int _n = n;
    int _nrhs = nrhs;
    int _ldb = ldb;
    dpttrs_(&_n, &_nrhs, d, e, B, &_ldb, info);
}

/* sgtcon - Condition number estimate for general tridiagonal matrix (single) */
/* Forward declaration */
extern void sgtcon_(const char *norm, const int *n, const float *dl, const float *d,
                    const float *du, const float *du2, const int *ipiv,
                    const float *anorm, float *rcond, float *work, int *iwork, int *info);
FBR_EXPORT void cblas_sgtcon(char norm, int n, const float *dl, const float *d,
                              const float *du, const float *du2, const int *ipiv,
                              float anorm, float *rcond, float *work, int *iwork, int *info) {
    int _n = n;
    sgtcon_(&norm, &_n, dl, d, du, du2, ipiv, &anorm, rcond, work, iwork, info);
}

/* dgtcon - Condition number estimate for general tridiagonal matrix (double) */
/* Forward declaration */
extern void dgtcon_(const char *norm, const int *n, const double *dl, const double *d,
                    const double *du, const double *du2, const int *ipiv,
                    const double *anorm, double *rcond, double *work, int *iwork, int *info);
FBR_EXPORT void cblas_dgtcon(char norm, int n, const double *dl, const double *d,
                              const double *du, const double *du2, const int *ipiv,
                              double anorm, double *rcond, double *work, int *iwork, int *info) {
    int _n = n;
    dgtcon_(&norm, &_n, dl, d, du, du2, ipiv, &anorm, rcond, work, iwork, info);
}
