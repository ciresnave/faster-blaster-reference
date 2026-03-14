/**
 * @file lapack_decomposition_cblas_wrappers.c
 * @brief cblas_* wrappers for faster-blaster-reference DLL — decomposition operations.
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
int cgebrd_ref(int m, int n, float _Complex *a, int lda, float *d, float *e, float _Complex *tauq, float _Complex *taup);
int cgehrd_ref(int n, int ilo, int ihi, float _Complex *a, int lda, float _Complex *tau);
int cgelqf_ref(int m, int n, float _Complex *a, int lda, float _Complex *tau, float _Complex *work, int lwork, int *info);
void chetrd_ref(char uplo, int n, float _Complex *a, int lda, float *d, float *e, float _Complex *tau, float _Complex *work, int lwork, int *info);
int chetrs_ref(const char *uplo, int n, int nrhs, const float _Complex *a, int lda, const int *ipiv, float _Complex *b, int ldb, int *info);
int cunmqr_ref(const char *side, const char *trans, int m, int n, int k, const float _Complex *a, int lda, const float _Complex *tau, float _Complex *c, int ldc, float _Complex *work, int lwork, int *info);
int dgebrd_ref(int m, int n, double *a, int lda, double *d, double *e, double *tauq, double *taup);
int dgehrd_ref(int n, int ilo, int ihi, double *a, int lda, double *tau);
int dgelqf_ref(int m, int n, double *a, int lda, double *tau, double *work, int lwork, int *info);
int dormqr_ref(const char *side, const char *trans, int m, int n, int k, const double *a, int lda, const double *tau, double *c, int ldc, double *work, int lwork, int *info);
void dsytrd_ref(char uplo, int n, double *a, int lda, double *d, double *e, double *tau, double *work, int lwork, int *info);
int sgebrd_ref(int m, int n, float *a, int lda, float *d, float *e, float *tauq, float *taup);
int sgehrd_ref(int n, int ilo, int ihi, float *a, int lda, float *tau);
int sgelqf_ref(int m, int n, float *a, int lda, float *tau, float *work, int lwork, int *info);
int sormqr_ref(const char *side, const char *trans, int m, int n, int k, const float *a, int lda, const float *tau, float *c, int ldc, float *work, int lwork, int *info);
void ssytrd_ref(char uplo, int n, float *a, int lda, float *d, float *e, float *tau, float *work, int lwork, int *info);
int zgebrd_ref(int m, int n, double _Complex *a, int lda, double *d, double *e, double _Complex *tauq, double _Complex *taup);
int zgehrd_ref(int n, int ilo, int ihi, double _Complex *a, int lda, double _Complex *tau);
int zgelqf_ref(int m, int n, double _Complex *a, int lda, double _Complex *tau, double _Complex *work, int lwork, int *info);
void zhetrd_ref(char uplo, int n, double _Complex *a, int lda, double *d, double *e, double _Complex *tau, double _Complex *work, int lwork, int *info);
int zhetrs_ref(const char *uplo, int n, int nrhs, const double _Complex *a, int lda, const int *ipiv, double _Complex *b, int ldb, int *info);
int zunmqr_ref(const char *side, const char *trans, int m, int n, int k, const double _Complex *a, int lda, const double _Complex *tau, double _Complex *c, int ldc, double _Complex *work, int lwork, int *info);

/* === Wrappers === */

FBR_EXPORT int cblas_cgebrd(int layout, int m, int n, float_complex *a, int lda, float *d, float *e, float_complex *tauq, float_complex *taup) {
    (void)layout;
    return cgebrd_ref(m, n, a, lda, d, e, tauq, taup);
}

FBR_EXPORT int cblas_cgehrd(int layout, int n, int ilo, int ihi, float_complex *a, int lda, float_complex *tau) {
    (void)layout;
    return cgehrd_ref(n, ilo, ihi, a, lda, tau);
}

FBR_EXPORT int cblas_cgelqf(int layout, int m, int n, float_complex *a, int lda, float_complex *tau, float_complex *work, int lwork, int *info) {
    (void)layout;
    return cgelqf_ref(m, n, a, lda, tau, work, lwork, info);
}

FBR_EXPORT void cblas_chetrd(int layout, int uplo, int n, float_complex *a, int lda, float *d, float *e, float_complex *tau, float_complex *work, int lwork, int *info) {
    (void)layout;
    chetrd_ref(fb_uplo_c(uplo), n, a, lda, d, e, tau, work, lwork, info);
}

FBR_EXPORT int cblas_chetrs(int layout, int uplo, int n, int nrhs, const float_complex *a, int lda, const int *ipiv, float_complex *b, int ldb, int *info) {
    (void)layout;
    return chetrs_ref(fb_uplo_p(uplo),  n,  nrhs,  a,  lda,  ipiv,  b,  ldb,  info);
}

FBR_EXPORT int cblas_cunmqr(int layout, int side, int trans, int m, int n, int k, const float_complex *a, int lda, const float_complex *tau, float_complex *c, int ldc, float_complex *work, int lwork, int *info) {
    (void)layout;
    return cunmqr_ref(fb_side_p(side), fb_trans_p(trans),  m,  n,  k,  a,  lda,  tau,  c,  ldc,  work,  lwork,  info);
}

FBR_EXPORT int cblas_dgebrd(int layout, int m, int n, double *a, int lda, double *d, double *e, double *tauq, double *taup) {
    (void)layout;
    return dgebrd_ref(m, n, a, lda, d, e, tauq, taup);
}

FBR_EXPORT int cblas_dgehrd(int layout, int n, int ilo, int ihi, double *a, int lda, double *tau) {
    (void)layout;
    return dgehrd_ref(n, ilo, ihi, a, lda, tau);
}

FBR_EXPORT int cblas_dgelqf(int layout, int m, int n, double *a, int lda, double *tau, double *work, int lwork, int *info) {
    (void)layout;
    return dgelqf_ref(m, n, a, lda, tau, work, lwork, info);
}

FBR_EXPORT int cblas_dormqr(int layout, int side, int trans, int m, int n, int k, const double *a, int lda, const double *tau, double *c, int ldc, double *work, int lwork, int *info) {
    (void)layout;
    return dormqr_ref(fb_side_p(side), fb_trans_p(trans),  m,  n,  k,  a,  lda,  tau,  c,  ldc,  work,  lwork,  info);
}

FBR_EXPORT void cblas_dsytrd(int layout, int uplo, int n, double *a, int lda, double *d, double *e, double *tau, double *work, int lwork, int *info) {
    (void)layout;
    dsytrd_ref(fb_uplo_c(uplo), n, a, lda, d, e, tau, work, lwork, info);
}

FBR_EXPORT int cblas_sgebrd(int layout, int m, int n, float *a, int lda, float *d, float *e, float *tauq, float *taup) {
    (void)layout;
    return sgebrd_ref(m, n, a, lda, d, e, tauq, taup);
}

FBR_EXPORT int cblas_sgehrd(int layout, int n, int ilo, int ihi, float *a, int lda, float *tau) {
    (void)layout;
    return sgehrd_ref(n, ilo, ihi, a, lda, tau);
}

FBR_EXPORT int cblas_sgelqf(int layout, int m, int n, float *a, int lda, float *tau, float *work, int lwork, int *info) {
    (void)layout;
    return sgelqf_ref(m, n, a, lda, tau, work, lwork, info);
}

FBR_EXPORT int cblas_sormqr(int layout, int side, int trans, int m, int n, int k, const float *a, int lda, const float *tau, float *c, int ldc, float *work, int lwork, int *info) {
    (void)layout;
    return sormqr_ref(fb_side_p(side), fb_trans_p(trans),  m,  n,  k,  a,  lda,  tau,  c,  ldc,  work,  lwork,  info);
}

FBR_EXPORT void cblas_ssytrd(int layout, int uplo, int n, float *a, int lda, float *d, float *e, float *tau, float *work, int lwork, int *info) {
    (void)layout;
    ssytrd_ref(fb_uplo_c(uplo), n, a, lda, d, e, tau, work, lwork, info);
}

FBR_EXPORT int cblas_zgebrd(int layout, int m, int n, double_complex *a, int lda, double *d, double *e, double_complex *tauq, double_complex *taup) {
    (void)layout;
    return zgebrd_ref(m, n, a, lda, d, e, tauq, taup);
}

FBR_EXPORT int cblas_zgehrd(int layout, int n, int ilo, int ihi, double_complex *a, int lda, double_complex *tau) {
    (void)layout;
    return zgehrd_ref(n, ilo, ihi, a, lda, tau);
}

FBR_EXPORT int cblas_zgelqf(int layout, int m, int n, double_complex *a, int lda, double_complex *tau, double_complex *work, int lwork, int *info) {
    (void)layout;
    return zgelqf_ref(m, n, a, lda, tau, work, lwork, info);
}

FBR_EXPORT void cblas_zhetrd(int layout, int uplo, int n, double_complex *a, int lda, double *d, double *e, double_complex *tau, double_complex *work, int lwork, int *info) {
    (void)layout;
    zhetrd_ref(fb_uplo_c(uplo), n, a, lda, d, e, tau, work, lwork, info);
}

FBR_EXPORT int cblas_zhetrs(int layout, int uplo, int n, int nrhs, const double_complex *a, int lda, const int *ipiv, double_complex *b, int ldb, int *info) {
    (void)layout;
    return zhetrs_ref(fb_uplo_p(uplo),  n,  nrhs,  a,  lda,  ipiv,  b,  ldb,  info);
}

FBR_EXPORT int cblas_zunmqr(int layout, int side, int trans, int m, int n, int k, const double_complex *a, int lda, const double_complex *tau, double_complex *c, int ldc, double_complex *work, int lwork, int *info) {
    (void)layout;
    return zunmqr_ref(fb_side_p(side), fb_trans_p(trans),  m,  n,  k,  a,  lda,  tau,  c,  ldc,  work,  lwork,  info);
}

/* ============================================================================
   GTTRF — LU factorization of general tridiagonal matrix
   ============================================================================ */

int sgttrf_ref(int n, float *dl, float *d, float *du, float *du2, int *ipiv, int *info);
int dgttrf_ref(int n, double *dl, double *d, double *du, double *du2, int *ipiv, int *info);
int cgttrf_ref(int n, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *du2, int *ipiv, int *info);
int zgttrf_ref(int n, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *du2, int *ipiv, int *info);

FBR_EXPORT int cblas_sgttrf(int layout, int n, float *dl, float *d, float *du, float *du2, int *ipiv, int *info) {
    (void)layout;
    return sgttrf_ref(n, dl, d, du, du2, ipiv, info);
}
FBR_EXPORT int cblas_dgttrf(int layout, int n, double *dl, double *d, double *du, double *du2, int *ipiv, int *info) {
    (void)layout;
    return dgttrf_ref(n, dl, d, du, du2, ipiv, info);
}
FBR_EXPORT int cblas_cgttrf(int layout, int n, float_complex *dl, float_complex *d, float_complex *du, float_complex *du2, int *ipiv, int *info) {
    (void)layout;
    return cgttrf_ref(n, dl, d, du, du2, ipiv, info);
}
FBR_EXPORT int cblas_zgttrf(int layout, int n, double_complex *dl, double_complex *d, double_complex *du, double_complex *du2, int *ipiv, int *info) {
    (void)layout;
    return zgttrf_ref(n, dl, d, du, du2, ipiv, info);
}

/* ============================================================================
   GTTRS — Solve tridiagonal system using GTTRF factors
   ============================================================================ */

int sgttrs_ref(char trans, int n, int nrhs, const float *dl, const float *d, const float *du, const float *du2, const int *ipiv, float *b, int ldb, int *info);
int dgttrs_ref(char trans, int n, int nrhs, const double *dl, const double *d, const double *du, const double *du2, const int *ipiv, double *b, int ldb, int *info);
int cgttrs_ref(char trans, int n, int nrhs, const float _Complex *dl, const float _Complex *d, const float _Complex *du, const float _Complex *du2, const int *ipiv, float _Complex *b, int ldb, int *info);
int zgttrs_ref(char trans, int n, int nrhs, const double _Complex *dl, const double _Complex *d, const double _Complex *du, const double _Complex *du2, const int *ipiv, double _Complex *b, int ldb, int *info);

FBR_EXPORT int cblas_sgttrs(int layout, int trans, int n, int nrhs, const float *dl, const float *d, const float *du, const float *du2, const int *ipiv, float *b, int ldb, int *info) {
    (void)layout;
    return sgttrs_ref(fb_trans_c(trans), n, nrhs, dl, d, du, du2, ipiv, b, ldb, info);
}
FBR_EXPORT int cblas_dgttrs(int layout, int trans, int n, int nrhs, const double *dl, const double *d, const double *du, const double *du2, const int *ipiv, double *b, int ldb, int *info) {
    (void)layout;
    return dgttrs_ref(fb_trans_c(trans), n, nrhs, dl, d, du, du2, ipiv, b, ldb, info);
}
FBR_EXPORT int cblas_cgttrs(int layout, int trans, int n, int nrhs, const float_complex *dl, const float_complex *d, const float_complex *du, const float_complex *du2, const int *ipiv, float_complex *b, int ldb, int *info) {
    (void)layout;
    return cgttrs_ref(fb_trans_c(trans), n, nrhs, dl, d, du, du2, ipiv, b, ldb, info);
}
FBR_EXPORT int cblas_zgttrs(int layout, int trans, int n, int nrhs, const double_complex *dl, const double_complex *d, const double_complex *du, const double_complex *du2, const int *ipiv, double_complex *b, int ldb, int *info) {
    (void)layout;
    return zgttrs_ref(fb_trans_c(trans), n, nrhs, dl, d, du, du2, ipiv, b, ldb, info);
}

/* ============================================================================
   PTTRF — L*D*L^T/L^H factorization of SPD/HPD tridiagonal matrix
   ============================================================================ */

int spttrf_ref(int n, float *d, float *e, int *info);
int dpttrf_ref(int n, double *d, double *e, int *info);
int cpttrf_ref(int n, float *d, float _Complex *e, int *info);
int zpttrf_ref(int n, double *d, double _Complex *e, int *info);

FBR_EXPORT int cblas_spttrf(int layout, int n, float *d, float *e, int *info) {
    (void)layout;
    return spttrf_ref(n, d, e, info);
}
FBR_EXPORT int cblas_dpttrf(int layout, int n, double *d, double *e, int *info) {
    (void)layout;
    return dpttrf_ref(n, d, e, info);
}
FBR_EXPORT int cblas_cpttrf(int layout, int n, float *d, float_complex *e, int *info) {
    (void)layout;
    return cpttrf_ref(n, d, e, info);
}
FBR_EXPORT int cblas_zpttrf(int layout, int n, double *d, double_complex *e, int *info) {
    (void)layout;
    return zpttrf_ref(n, d, e, info);
}

/* ============================================================================
   PTTRS — Solve SPD/HPD tridiagonal system using PTTRF factors
   ============================================================================ */

int spttrs_ref(int n, int nrhs, const float *d, const float *e, float *b, int ldb, int *info);
int dpttrs_ref(int n, int nrhs, const double *d, const double *e, double *b, int ldb, int *info);
int cpttrs_ref(char uplo, int n, int nrhs, const float *d, const float _Complex *e, float _Complex *b, int ldb, int *info);
int zpttrs_ref(char uplo, int n, int nrhs, const double *d, const double _Complex *e, double _Complex *b, int ldb, int *info);

FBR_EXPORT int cblas_spttrs(int layout, int n, int nrhs, const float *d, const float *e, float *b, int ldb, int *info) {
    (void)layout;
    return spttrs_ref(n, nrhs, d, e, b, ldb, info);
}
FBR_EXPORT int cblas_dpttrs(int layout, int n, int nrhs, const double *d, const double *e, double *b, int ldb, int *info) {
    (void)layout;
    return dpttrs_ref(n, nrhs, d, e, b, ldb, info);
}
FBR_EXPORT int cblas_cpttrs(int layout, int uplo, int n, int nrhs, const float *d, const float_complex *e, float_complex *b, int ldb, int *info) {
    (void)layout;
    return cpttrs_ref(fb_uplo_c(uplo), n, nrhs, d, e, b, ldb, info);
}
FBR_EXPORT int cblas_zpttrs(int layout, int uplo, int n, int nrhs, const double *d, const double_complex *e, double_complex *b, int ldb, int *info) {
    (void)layout;
    return zpttrs_ref(fb_uplo_c(uplo), n, nrhs, d, e, b, ldb, info);
}

/* ============================================================================
   CGBTRS / ZGBTRS — solve banded LU system  (C/Z complex variants)
   The real S/D variants (cblas_sgbtrs, cblas_dgbtrs) live in
   lapack_drivers_cblas_wrappers.c using a different (char-based) convention.
   ============================================================================ */

int cgbtrs_ref(char trans, int n, int kl, int ku, int nrhs,
               const float _Complex *AB, int ldab, const int *ipiv,
               float _Complex *B, int ldb);
int zgbtrs_ref(char trans, int n, int kl, int ku, int nrhs,
               const double _Complex *AB, int ldab, const int *ipiv,
               double _Complex *B, int ldb);

FBR_EXPORT int cblas_cgbtrs(int layout, int trans, int n, int kl, int ku, int nrhs,
                             const float_complex *AB, int ldab, const int *ipiv,
                             float_complex *B, int ldb) {
    (void)layout;
    return cgbtrs_ref(fb_trans_c(trans), n, kl, ku, nrhs, AB, ldab, ipiv, B, ldb);
}
FBR_EXPORT int cblas_zgbtrs(int layout, int trans, int n, int kl, int ku, int nrhs,
                             const double_complex *AB, int ldab, const int *ipiv,
                             double_complex *B, int ldb) {
    (void)layout;
    return zgbtrs_ref(fb_trans_c(trans), n, kl, ku, nrhs, AB, ldab, ipiv, B, ldb);
}

/* ============================================================================
   SPBTRF / DPBTRF / CPBTRF / ZPBTRF — banded Cholesky factorization
   ============================================================================ */

int spbtrf_ref(char uplo, int n, int kd, float *AB, int ldab);
int dpbtrf_ref(char uplo, int n, int kd, double *AB, int ldab);
int cpbtrf_ref(char uplo, int n, int kd, float _Complex *AB, int ldab);
int zpbtrf_ref(char uplo, int n, int kd, double _Complex *AB, int ldab);

FBR_EXPORT int cblas_spbtrf(int layout, int uplo, int n, int kd, float *AB, int ldab) {
    (void)layout;
    return spbtrf_ref(fb_uplo_c(uplo), n, kd, AB, ldab);
}
FBR_EXPORT int cblas_dpbtrf(int layout, int uplo, int n, int kd, double *AB, int ldab) {
    (void)layout;
    return dpbtrf_ref(fb_uplo_c(uplo), n, kd, AB, ldab);
}
FBR_EXPORT int cblas_cpbtrf(int layout, int uplo, int n, int kd, float_complex *AB, int ldab) {
    (void)layout;
    return cpbtrf_ref(fb_uplo_c(uplo), n, kd, AB, ldab);
}
FBR_EXPORT int cblas_zpbtrf(int layout, int uplo, int n, int kd, double_complex *AB, int ldab) {
    (void)layout;
    return zpbtrf_ref(fb_uplo_c(uplo), n, kd, AB, ldab);
}

/* ============================================================================
   SPBTRS / DPBTRS / CPBTRS / ZPBTRS — banded Cholesky solve
   ============================================================================ */

int spbtrs_ref(char uplo, int n, int kd, int nrhs,
               const float *AB, int ldab, float *B, int ldb);
int dpbtrs_ref(char uplo, int n, int kd, int nrhs,
               const double *AB, int ldab, double *B, int ldb);
int cpbtrs_ref(char uplo, int n, int kd, int nrhs,
               const float _Complex *AB, int ldab, float _Complex *B, int ldb);
int zpbtrs_ref(char uplo, int n, int kd, int nrhs,
               const double _Complex *AB, int ldab, double _Complex *B, int ldb);

FBR_EXPORT int cblas_spbtrs(int layout, int uplo, int n, int kd, int nrhs,
                             const float *AB, int ldab, float *B, int ldb) {
    (void)layout;
    return spbtrs_ref(fb_uplo_c(uplo), n, kd, nrhs, AB, ldab, B, ldb);
}
FBR_EXPORT int cblas_dpbtrs(int layout, int uplo, int n, int kd, int nrhs,
                             const double *AB, int ldab, double *B, int ldb) {
    (void)layout;
    return dpbtrs_ref(fb_uplo_c(uplo), n, kd, nrhs, AB, ldab, B, ldb);
}
FBR_EXPORT int cblas_cpbtrs(int layout, int uplo, int n, int kd, int nrhs,
                             const float_complex *AB, int ldab, float_complex *B, int ldb) {
    (void)layout;
    return cpbtrs_ref(fb_uplo_c(uplo), n, kd, nrhs, AB, ldab, B, ldb);
}
FBR_EXPORT int cblas_zpbtrs(int layout, int uplo, int n, int kd, int nrhs,
                             const double_complex *AB, int ldab, double_complex *B, int ldb) {
    (void)layout;
    return zpbtrs_ref(fb_uplo_c(uplo), n, kd, nrhs, AB, ldab, B, ldb);
}

/* ============================================================
   SPPTRF / DPPTRF / CPPTRF / ZPPTRF  — Packed Cholesky factorization
   SPPTRS / DPPTRS / CPPTRS / ZPPTRS  — Packed Cholesky solve
   (replaces stub cblas_*pptrf / cblas_*pptrs in computational wrappers)
   ============================================================ */
int spptrf_ref(char uplo, int n, float           *ap);
int dpptrf_ref(char uplo, int n, double          *ap);
int cpptrf_ref(char uplo, int n, float  _Complex *ap);
int zpptrf_ref(char uplo, int n, double _Complex *ap);

int spptrs_ref(char uplo, int n, int nrhs, const float           *ap, float           *b, int ldb);
int dpptrs_ref(char uplo, int n, int nrhs, const double          *ap, double          *b, int ldb);
int cpptrs_ref(char uplo, int n, int nrhs, const float  _Complex *ap, float  _Complex *b, int ldb);
int zpptrs_ref(char uplo, int n, int nrhs, const double _Complex *ap, double _Complex *b, int ldb);

FBR_EXPORT int cblas_spptrf(int layout, int uplo, int n, float *ap) {
    (void)layout;
    return spptrf_ref(fb_uplo_c(uplo), n, ap);
}
FBR_EXPORT int cblas_dpptrf(int layout, int uplo, int n, double *ap) {
    (void)layout;
    return dpptrf_ref(fb_uplo_c(uplo), n, ap);
}
FBR_EXPORT int cblas_cpptrf(int layout, int uplo, int n, float_complex *ap) {
    (void)layout;
    return cpptrf_ref(fb_uplo_c(uplo), n, ap);
}
FBR_EXPORT int cblas_zpptrf(int layout, int uplo, int n, double_complex *ap) {
    (void)layout;
    return zpptrf_ref(fb_uplo_c(uplo), n, ap);
}

FBR_EXPORT int cblas_spptrs(int layout, int uplo, int n, int nrhs,
                             const float *ap, float *b, int ldb) {
    (void)layout;
    return spptrs_ref(fb_uplo_c(uplo), n, nrhs, ap, b, ldb);
}
FBR_EXPORT int cblas_dpptrs(int layout, int uplo, int n, int nrhs,
                             const double *ap, double *b, int ldb) {
    (void)layout;
    return dpptrs_ref(fb_uplo_c(uplo), n, nrhs, ap, b, ldb);
}
FBR_EXPORT int cblas_cpptrs(int layout, int uplo, int n, int nrhs,
                             const float_complex *ap, float_complex *b, int ldb) {
    (void)layout;
    return cpptrs_ref(fb_uplo_c(uplo), n, nrhs, ap, b, ldb);
}
FBR_EXPORT int cblas_zpptrs(int layout, int uplo, int n, int nrhs,
                             const double_complex *ap, double_complex *b, int ldb) {
    (void)layout;
    return zpptrs_ref(fb_uplo_c(uplo), n, nrhs, ap, b, ldb);
}

/* ===== SSYTRF / DSYTRF / CSYTRF / ZSYTRF / CHETRF / ZHETRF ===== */
/* Symmetric/Hermitian indefinite LDL^T or LDL^H factorization.    */

extern int ssytrf_ref(char uplo, int n, float *a, int lda, int *ipiv);
extern int dsytrf_ref(char uplo, int n, double *a, int lda, int *ipiv);
extern int csytrf_ref(char uplo, int n, float_complex *a, int lda, int *ipiv);
extern int zsytrf_ref(char uplo, int n, double_complex *a, int lda, int *ipiv);
extern int chetrf_ref(char uplo, int n, float_complex *a, int lda, int *ipiv);
extern int zhetrf_ref(char uplo, int n, double_complex *a, int lda, int *ipiv);

FBR_EXPORT int cblas_ssytrf(int layout, int uplo, int n, float *a, int lda, int *ipiv) {
    (void)layout;
    return ssytrf_ref(fb_uplo_c(uplo), n, a, lda, ipiv);
}
FBR_EXPORT int cblas_dsytrf(int layout, int uplo, int n, double *a, int lda, int *ipiv) {
    (void)layout;
    return dsytrf_ref(fb_uplo_c(uplo), n, a, lda, ipiv);
}
FBR_EXPORT int cblas_csytrf(int layout, int uplo, int n, float_complex *a, int lda, int *ipiv) {
    (void)layout;
    return csytrf_ref(fb_uplo_c(uplo), n, a, lda, ipiv);
}
FBR_EXPORT int cblas_zsytrf(int layout, int uplo, int n, double_complex *a, int lda, int *ipiv) {
    (void)layout;
    return zsytrf_ref(fb_uplo_c(uplo), n, a, lda, ipiv);
}
FBR_EXPORT int cblas_chetrf(int layout, int uplo, int n, float_complex *a, int lda, int *ipiv) {
    (void)layout;
    return chetrf_ref(fb_uplo_c(uplo), n, a, lda, ipiv);
}
FBR_EXPORT int cblas_zhetrf(int layout, int uplo, int n, double_complex *a, int lda, int *ipiv) {
    (void)layout;
    return zhetrf_ref(fb_uplo_c(uplo), n, a, lda, ipiv);
}

/* ===== LAPACKE_-style SYTRF/HETRF wrappers (char uplo, LAPACKE_ prefix) ===== */
/* These match the LAPACKE standard: int layout, char uplo ('U'/'L').           */
/* The existing cblas_*sytrf / cblas_*hetrf wrappers are kept for compatibility. */
FBR_EXPORT int LAPACKE_ssytrf(int layout, char uplo, int n, float *a, int lda, int *ipiv) {
    (void)layout;
    return ssytrf_ref(uplo, n, a, lda, ipiv);
}
FBR_EXPORT int LAPACKE_dsytrf(int layout, char uplo, int n, double *a, int lda, int *ipiv) {
    (void)layout;
    return dsytrf_ref(uplo, n, a, lda, ipiv);
}
FBR_EXPORT int LAPACKE_csytrf(int layout, char uplo, int n, float_complex *a, int lda, int *ipiv) {
    (void)layout;
    return csytrf_ref(uplo, n, a, lda, ipiv);
}
FBR_EXPORT int LAPACKE_zsytrf(int layout, char uplo, int n, double_complex *a, int lda, int *ipiv) {
    (void)layout;
    return zsytrf_ref(uplo, n, a, lda, ipiv);
}
FBR_EXPORT int LAPACKE_chetrf(int layout, char uplo, int n, float_complex *a, int lda, int *ipiv) {
    (void)layout;
    return chetrf_ref(uplo, n, a, lda, ipiv);
}
FBR_EXPORT int LAPACKE_zhetrf(int layout, char uplo, int n, double_complex *a, int lda, int *ipiv) {
    (void)layout;
    return zhetrf_ref(uplo, n, a, lda, ipiv);
}

/* ===== SSYCON / DSYCON / CSYCON / ZSYCON / CHECON / ZHECON ===== */
/* Condition number estimation after LDL^T or LDL^H factorization.  */

extern int ssycon_ref(char uplo, int n, const float *a, int lda,
                      const int *ipiv, float anorm, float *rcond,
                      float *work, int *iwork, int *info);
extern int dsycon_ref(char uplo, int n, const double *a, int lda,
                      const int *ipiv, double anorm, double *rcond,
                      double *work, int *iwork, int *info);
extern int checon_ref(char uplo, int n, const float _Complex *a, int lda,
                      const int *ipiv, float anorm, float *rcond,
                      float _Complex *work, int *info);
extern int zhecon_ref(char uplo, int n, const double _Complex *a, int lda,
                      const int *ipiv, double anorm, double *rcond,
                      double _Complex *work, int *info);
extern int csycon_ref(char uplo, int n, const float _Complex *a, int lda,
                      const int *ipiv, float anorm, float *rcond,
                      float _Complex *work, int *info);
extern int zsycon_ref(char uplo, int n, const double _Complex *a, int lda,
                      const int *ipiv, double anorm, double *rcond,
                      double _Complex *work, int *info);

FBR_EXPORT int cblas_ssycon(int layout, int uplo, int n, const float *a, int lda,
                             const int *ipiv, float anorm, float *rcond,
                             float *work, int *iwork, int *info) {
    (void)layout;
    return ssycon_ref(fb_uplo_c(uplo), n, a, lda, ipiv, anorm, rcond, work, iwork, info);
}
FBR_EXPORT int cblas_dsycon(int layout, int uplo, int n, const double *a, int lda,
                             const int *ipiv, double anorm, double *rcond,
                             double *work, int *iwork, int *info) {
    (void)layout;
    return dsycon_ref(fb_uplo_c(uplo), n, a, lda, ipiv, anorm, rcond, work, iwork, info);
}
FBR_EXPORT int cblas_checon(int layout, int uplo, int n, const float _Complex *a, int lda,
                             const int *ipiv, float anorm, float *rcond,
                             float _Complex *work, int *info) {
    (void)layout;
    return checon_ref(fb_uplo_c(uplo), n, a, lda, ipiv, anorm, rcond, work, info);
}
FBR_EXPORT int cblas_zhecon(int layout, int uplo, int n, const double _Complex *a, int lda,
                             const int *ipiv, double anorm, double *rcond,
                             double _Complex *work, int *info) {
    (void)layout;
    return zhecon_ref(fb_uplo_c(uplo), n, a, lda, ipiv, anorm, rcond, work, info);
}
FBR_EXPORT int cblas_csycon(int layout, int uplo, int n, const float _Complex *a, int lda,
                             const int *ipiv, float anorm, float *rcond,
                             float _Complex *work, int *info) {
    (void)layout;
    return csycon_ref(fb_uplo_c(uplo), n, a, lda, ipiv, anorm, rcond, work, info);
}
FBR_EXPORT int cblas_zsycon(int layout, int uplo, int n, const double _Complex *a, int lda,
                             const int *ipiv, double anorm, double *rcond,
                             double _Complex *work, int *info) {
    (void)layout;
    return zsycon_ref(fb_uplo_c(uplo), n, a, lda, ipiv, anorm, rcond, work, info);
}
/* ===== SPOCON / DPOCON / CPOCON / ZPOCON ===== */
extern int spocon_ref(char uplo, int n, const float *a, int lda, float anorm, float *rcond, float *work, int *iwork,
                      int *info);
extern int dpocon_ref(char uplo, int n, const double *a, int lda, double anorm, double *rcond, double *work, int *iwork,
                      int *info);
extern int cpocon_ref(char uplo, int n, const float _Complex *a, int lda, float anorm, float *rcond, float *rwork,
                      int *info);
extern int zpocon_ref(char uplo, int n, const double _Complex *a, int lda, double anorm, double *rcond, double *rwork,
                      int *info);

FBR_EXPORT int cblas_spocon(char uplo, int n, const float *a, int lda, float anorm, float *rcond, float *work,
                            int *iwork, int *info) {
    return spocon_ref(uplo, n, a, lda, anorm, rcond, work, iwork, info);
}
FBR_EXPORT int cblas_dpocon(char uplo, int n, const double *a, int lda, double anorm, double *rcond, double *work,
                            int *iwork, int *info) {
    return dpocon_ref(uplo, n, a, lda, anorm, rcond, work, iwork, info);
}
FBR_EXPORT int cblas_cpocon(char uplo, int n, const float _Complex *a, int lda, float anorm, float *rcond, float *rwork,
                            int *info) {
    return cpocon_ref(uplo, n, a, lda, anorm, rcond, rwork, info);
}
FBR_EXPORT int cblas_zpocon(char uplo, int n, const double _Complex *a, int lda, double anorm, double *rcond,
                            double *rwork, int *info) {
    return zpocon_ref(uplo, n, a, lda, anorm, rcond, rwork, info);
}

/* ===== SGECON / DGECON / CGECON / ZGECON ===== */
extern int sgecon_ref(char norm, int n, const float *a, int lda, float anorm, float *rcond, float *work, int *iwork,
                      int *info);
extern int dgecon_ref(char norm, int n, const double *a, int lda, double anorm, double *rcond, double *work, int *iwork,
                      int *info);
extern int cgecon_ref(char norm, int n, const float _Complex *a, int lda, float anorm, float *rcond,
                      float _Complex *work, float *rwork, int *info);
extern int zgecon_ref(char norm, int n, const double _Complex *a, int lda, double anorm, double *rcond,
                      double _Complex *work, double *rwork, int *info);

FBR_EXPORT int cblas_sgecon(char norm, int n, const float *a, int lda, float anorm, float *rcond, float *work,
                            int *iwork, int *info) {
    return sgecon_ref(norm, n, a, lda, anorm, rcond, work, iwork, info);
}
FBR_EXPORT int cblas_dgecon(char norm, int n, const double *a, int lda, double anorm, double *rcond, double *work,
                            int *iwork, int *info) {
    return dgecon_ref(norm, n, a, lda, anorm, rcond, work, iwork, info);
}
FBR_EXPORT int cblas_cgecon(char norm, int n, const float _Complex *a, int lda, float anorm, float *rcond,
                            float _Complex *work, float *rwork, int *info) {
    return cgecon_ref(norm, n, a, lda, anorm, rcond, work, rwork, info);
}
FBR_EXPORT int cblas_zgecon(char norm, int n, const double _Complex *a, int lda, double anorm, double *rcond,
                            double _Complex *work, double *rwork, int *info) {
    return zgecon_ref(norm, n, a, lda, anorm, rcond, work, rwork, info);
}

/* ===== STRCON / DTRCON / CTRCON / ZTRCON ===== */
extern int strcon_ref(char norm, char uplo, char diag, int n, const float *a, int lda, float *rcond, float *work,
                      int *iwork, int *info);
extern int dtrcon_ref(char norm, char uplo, char diag, int n, const double *a, int lda, double *rcond, double *work,
                      int *iwork, int *info);
extern int ctrcon_ref(char norm, char uplo, char diag, int n, const float _Complex *a, int lda, float *rcond,
                      float _Complex *work, float *rwork, int *info);
extern int ztrcon_ref(char norm, char uplo, char diag, int n, const double _Complex *a, int lda, double *rcond,
                      double _Complex *work, double *rwork, int *info);

FBR_EXPORT int cblas_strcon(char norm, char uplo, char diag, int n, const float *a, int lda, float *rcond, float *work,
                            int *iwork, int *info) {
    return strcon_ref(norm, uplo, diag, n, a, lda, rcond, work, iwork, info);
}
FBR_EXPORT int cblas_dtrcon(char norm, char uplo, char diag, int n, const double *a, int lda, double *rcond,
                            double *work, int *iwork, int *info) {
    return dtrcon_ref(norm, uplo, diag, n, a, lda, rcond, work, iwork, info);
}
FBR_EXPORT int cblas_ctrcon(char norm, char uplo, char diag, int n, const float _Complex *a, int lda, float *rcond,
                            float _Complex *work, float *rwork, int *info) {
    return ctrcon_ref(norm, uplo, diag, n, a, lda, rcond, work, rwork, info);
}
FBR_EXPORT int cblas_ztrcon(char norm, char uplo, char diag, int n, const double _Complex *a, int lda, double *rcond,
                            double _Complex *work, double *rwork, int *info) {
    return ztrcon_ref(norm, uplo, diag, n, a, lda, rcond, work, rwork, info);
}

/* ===== STBCON / DTBCON / CTBCON / ZTBCON ===== */
extern int stbcon_ref(char norm, char uplo, char diag, int n, int kd, const float *ab, int ldab, float *rcond,
                      float *work, int *iwork, int *info);
extern int dtbcon_ref(char norm, char uplo, char diag, int n, int kd, const double *ab, int ldab, double *rcond,
                      double *work, int *iwork, int *info);
extern int ctbcon_ref(char norm, char uplo, char diag, int n, int kd, const float _Complex *ab, int ldab, float *rcond,
                      float _Complex *work, float *rwork, int *info);
extern int ztbcon_ref(char norm, char uplo, char diag, int n, int kd, const double _Complex *ab, int ldab,
                      double *rcond, double _Complex *work, double *rwork, int *info);

FBR_EXPORT int cblas_stbcon(char norm, char uplo, char diag, int n, int kd, const float *ab, int ldab, float *rcond,
                            float *work, int *iwork, int *info) {
    return stbcon_ref(norm, uplo, diag, n, kd, ab, ldab, rcond, work, iwork, info);
}
FBR_EXPORT int cblas_dtbcon(char norm, char uplo, char diag, int n, int kd, const double *ab, int ldab, double *rcond,
                            double *work, int *iwork, int *info) {
    return dtbcon_ref(norm, uplo, diag, n, kd, ab, ldab, rcond, work, iwork, info);
}
FBR_EXPORT int cblas_ctbcon(char norm, char uplo, char diag, int n, int kd, const float _Complex *ab, int ldab,
                            float *rcond, float _Complex *work, float *rwork, int *info) {
    return ctbcon_ref(norm, uplo, diag, n, kd, ab, ldab, rcond, work, rwork, info);
}
FBR_EXPORT int cblas_ztbcon(char norm, char uplo, char diag, int n, int kd, const double _Complex *ab, int ldab,
                            double *rcond, double _Complex *work, double *rwork, int *info) {
    return ztbcon_ref(norm, uplo, diag, n, kd, ab, ldab, rcond, work, rwork, info);
}

/* ===== STPCON / DTPCON / CTPCON / ZTPCON ===== */
extern int stpcon_ref(char norm, char uplo, char diag, int n, const float *ap, float *rcond, float *work, int *iwork,
                      int *info);
extern int dtpcon_ref(char norm, char uplo, char diag, int n, const double *ap, double *rcond, double *work, int *iwork,
                      int *info);
extern int ctpcon_ref(char norm, char uplo, char diag, int n, const float _Complex *ap, float *rcond,
                      float _Complex *work, float *rwork, int *info);
extern int ztpcon_ref(char norm, char uplo, char diag, int n, const double _Complex *ap, double *rcond,
                      double _Complex *work, double *rwork, int *info);

FBR_EXPORT int cblas_stpcon(char norm, char uplo, char diag, int n, const float *ap, float *rcond, float *work,
                            int *iwork, int *info) {
    return stpcon_ref(norm, uplo, diag, n, ap, rcond, work, iwork, info);
}
FBR_EXPORT int cblas_dtpcon(char norm, char uplo, char diag, int n, const double *ap, double *rcond, double *work,
                            int *iwork, int *info) {
    return dtpcon_ref(norm, uplo, diag, n, ap, rcond, work, iwork, info);
}
FBR_EXPORT int cblas_ctpcon(char norm, char uplo, char diag, int n, const float _Complex *ap, float *rcond,
                            float _Complex *work, float *rwork, int *info) {
    return ctpcon_ref(norm, uplo, diag, n, ap, rcond, work, rwork, info);
}
FBR_EXPORT int cblas_ztpcon(char norm, char uplo, char diag, int n, const double _Complex *ap, double *rcond,
                            double _Complex *work, double *rwork, int *info) {
    return ztpcon_ref(norm, uplo, diag, n, ap, rcond, work, rwork, info);
}

/* ===== SGBEQU / DGBEQU / CGBEQU / ZGBEQU ===== */
extern int sgbequ_ref(int m, int n, int kl, int ku, const float *ab, int ldab, float *r, float *c, float *rowcnd,
                      float *colcnd, float *amax, int *info);
extern int dgbequ_ref(int m, int n, int kl, int ku, const double *ab, int ldab, double *r, double *c, double *rowcnd,
                      double *colcnd, double *amax, int *info);
extern int cgbequ_ref(int m, int n, int kl, int ku, const float _Complex *ab, int ldab, float *r, float *c,
                      float *rowcnd, float *colcnd, float *amax, int *info);
extern int zgbequ_ref(int m, int n, int kl, int ku, const double _Complex *ab, int ldab, double *r, double *c,
                      double *rowcnd, double *colcnd, double *amax, int *info);

FBR_EXPORT int cblas_sgbequ(int m, int n, int kl, int ku, const float *ab, int ldab, float *r, float *c, float *rowcnd,
                            float *colcnd, float *amax, int *info) {
    return sgbequ_ref(m, n, kl, ku, ab, ldab, r, c, rowcnd, colcnd, amax, info);
}
FBR_EXPORT int cblas_dgbequ(int m, int n, int kl, int ku, const double *ab, int ldab, double *r, double *c,
                            double *rowcnd, double *colcnd, double *amax, int *info) {
    return dgbequ_ref(m, n, kl, ku, ab, ldab, r, c, rowcnd, colcnd, amax, info);
}
FBR_EXPORT int cblas_cgbequ(int m, int n, int kl, int ku, const float _Complex *ab, int ldab, float *r, float *c,
                            float *rowcnd, float *colcnd, float *amax, int *info) {
    return cgbequ_ref(m, n, kl, ku, ab, ldab, r, c, rowcnd, colcnd, amax, info);
}
FBR_EXPORT int cblas_zgbequ(int m, int n, int kl, int ku, const double _Complex *ab, int ldab, double *r, double *c,
                            double *rowcnd, double *colcnd, double *amax, int *info) {
    return zgbequ_ref(m, n, kl, ku, ab, ldab, r, c, rowcnd, colcnd, amax, info);
}

/* ===== SGEEQU / DGEEQU / CGEEQU / ZGEEQU ===== */
extern int sgeequ_ref(int m, int n, const float *a, int lda, float *r, float *c, float *rowcnd, float *colcnd,
                      float *amax, int *info);
extern int dgeequ_ref(int m, int n, const double *a, int lda, double *r, double *c, double *rowcnd, double *colcnd,
                      double *amax, int *info);
extern int cgeequ_ref(int m, int n, const float _Complex *a, int lda, float *r, float *c, float *rowcnd, float *colcnd,
                      float *amax, int *info);
extern int zgeequ_ref(int m, int n, const double _Complex *a, int lda, double *r, double *c, double *rowcnd,
                      double *colcnd, double *amax, int *info);

FBR_EXPORT int cblas_sgeequ(int m, int n, const float *a, int lda, float *r, float *c, float *rowcnd, float *colcnd,
                            float *amax, int *info) {
    return sgeequ_ref(m, n, a, lda, r, c, rowcnd, colcnd, amax, info);
}
FBR_EXPORT int cblas_dgeequ(int m, int n, const double *a, int lda, double *r, double *c, double *rowcnd,
                            double *colcnd, double *amax, int *info) {
    return dgeequ_ref(m, n, a, lda, r, c, rowcnd, colcnd, amax, info);
}
FBR_EXPORT int cblas_cgeequ(int m, int n, const float _Complex *a, int lda, float *r, float *c, float *rowcnd,
                            float *colcnd, float *amax, int *info) {
    return cgeequ_ref(m, n, a, lda, r, c, rowcnd, colcnd, amax, info);
}
FBR_EXPORT int cblas_zgeequ(int m, int n, const double _Complex *a, int lda, double *r, double *c, double *rowcnd,
                            double *colcnd, double *amax, int *info) {
    return zgeequ_ref(m, n, a, lda, r, c, rowcnd, colcnd, amax, info);
}

/* ===== SPBEQU / DPBEQU / CPBEQU / ZPBEQU ===== */
extern int spbequ_ref(char uplo, int n, int kd, const float *ab, int ldab, float *s, float *scond, float *amax,
                      int *info);
extern int dpbequ_ref(char uplo, int n, int kd, const double *ab, int ldab, double *s, double *scond, double *amax,
                      int *info);
extern int cpbequ_ref(char uplo, int n, int kd, const float _Complex *ab, int ldab, float *s, float *scond, float *amax,
                      int *info);
extern int zpbequ_ref(char uplo, int n, int kd, const double _Complex *ab, int ldab, double *s, double *scond,
                      double *amax, int *info);

FBR_EXPORT int cblas_spbequ(char uplo, int n, int kd, const float *ab, int ldab, float *s, float *scond, float *amax,
                            int *info) {
    return spbequ_ref(uplo, n, kd, ab, ldab, s, scond, amax, info);
}
FBR_EXPORT int cblas_dpbequ(char uplo, int n, int kd, const double *ab, int ldab, double *s, double *scond,
                            double *amax, int *info) {
    return dpbequ_ref(uplo, n, kd, ab, ldab, s, scond, amax, info);
}
FBR_EXPORT int cblas_cpbequ(char uplo, int n, int kd, const float _Complex *ab, int ldab, float *s, float *scond,
                            float *amax, int *info) {
    return cpbequ_ref(uplo, n, kd, ab, ldab, s, scond, amax, info);
}
FBR_EXPORT int cblas_zpbequ(char uplo, int n, int kd, const double _Complex *ab, int ldab, double *s, double *scond,
                            double *amax, int *info) {
    return zpbequ_ref(uplo, n, kd, ab, ldab, s, scond, amax, info);
}

/* ===== SPOEQU / DPOEQU / CPOEQU / ZPOEQU ===== */
extern int spoequ_ref(int n, const float *a, int lda, float *s, float *scond, float *amax, int *info);
extern int dpoequ_ref(int n, const double *a, int lda, double *s, double *scond, double *amax, int *info);
extern int cpoequ_ref(int n, const float _Complex *a, int lda, float *s, float *scond, float *amax, int *info);
extern int zpoequ_ref(int n, const double _Complex *a, int lda, double *s, double *scond, double *amax, int *info);

FBR_EXPORT int cblas_spoequ(int n, const float *a, int lda, float *s, float *scond, float *amax, int *info) {
    return spoequ_ref(n, a, lda, s, scond, amax, info);
}
FBR_EXPORT int cblas_dpoequ(int n, const double *a, int lda, double *s, double *scond, double *amax, int *info) {
    return dpoequ_ref(n, a, lda, s, scond, amax, info);
}
FBR_EXPORT int cblas_cpoequ(int n, const float _Complex *a, int lda, float *s, float *scond, float *amax, int *info) {
    return cpoequ_ref(n, a, lda, s, scond, amax, info);
}
FBR_EXPORT int cblas_zpoequ(int n, const double _Complex *a, int lda, double *s, double *scond, double *amax,
                            int *info) {
    return zpoequ_ref(n, a, lda, s, scond, amax, info);
}

/* ===== SPPEQU / DPPEQU / CPPEQU / ZPPEQU ===== */
extern int sppequ_ref(char uplo, int n, const float *ap, float *s, float *scond, float *amax, int *info);
extern int dppequ_ref(char uplo, int n, const double *ap, double *s, double *scond, double *amax, int *info);
extern int cppequ_ref(char uplo, int n, const float _Complex *ap, float *s, float *scond, float *amax, int *info);
extern int zppequ_ref(char uplo, int n, const double _Complex *ap, double *s, double *scond, double *amax, int *info);

FBR_EXPORT int cblas_sppequ(char uplo, int n, const float *ap, float *s, float *scond, float *amax, int *info) {
    return sppequ_ref(uplo, n, ap, s, scond, amax, info);
}
FBR_EXPORT int cblas_dppequ(char uplo, int n, const double *ap, double *s, double *scond, double *amax, int *info) {
    return dppequ_ref(uplo, n, ap, s, scond, amax, info);
}
FBR_EXPORT int cblas_cppequ(char uplo, int n, const float _Complex *ap, float *s, float *scond, float *amax,
                            int *info) {
    return cppequ_ref(uplo, n, ap, s, scond, amax, info);
}
FBR_EXPORT int cblas_zppequ(char uplo, int n, const double _Complex *ap, double *s, double *scond, double *amax,
                            int *info) {
    return zppequ_ref(uplo, n, ap, s, scond, amax, info);
}

/* ===== SGBCON / DGBCON / CGBCON / ZGBCON ===== */
extern int sgbcon_ref(char norm, int n, int kl, int ku, const float *ab, int ldab, const int *ipiv, float anorm,
                      float *rcond, float *work, int *iwork, int *info);
extern int dgbcon_ref(char norm, int n, int kl, int ku, const double *ab, int ldab, const int *ipiv, double anorm,
                      double *rcond, double *work, int *iwork, int *info);
extern int cgbcon_ref(char norm, int n, int kl, int ku, const float _Complex *ab, int ldab, const int *ipiv,
                      float anorm, float *rcond, float _Complex *work, float *rwork, int *info);
extern int zgbcon_ref(char norm, int n, int kl, int ku, const double _Complex *ab, int ldab, const int *ipiv,
                      double anorm, double *rcond, double _Complex *work, double *rwork, int *info);

FBR_EXPORT int cblas_sgbcon(char norm, int n, int kl, int ku, const float *ab, int ldab, const int *ipiv, float anorm,
                            float *rcond, float *work, int *iwork, int *info) {
    return sgbcon_ref(norm, n, kl, ku, ab, ldab, ipiv, anorm, rcond, work, iwork, info);
}
FBR_EXPORT int cblas_dgbcon(char norm, int n, int kl, int ku, const double *ab, int ldab, const int *ipiv, double anorm,
                            double *rcond, double *work, int *iwork, int *info) {
    return dgbcon_ref(norm, n, kl, ku, ab, ldab, ipiv, anorm, rcond, work, iwork, info);
}
FBR_EXPORT int cblas_cgbcon(char norm, int n, int kl, int ku, const float _Complex *ab, int ldab, const int *ipiv,
                            float anorm, float *rcond, float _Complex *work, float *rwork, int *info) {
    return cgbcon_ref(norm, n, kl, ku, ab, ldab, ipiv, anorm, rcond, work, rwork, info);
}
FBR_EXPORT int cblas_zgbcon(char norm, int n, int kl, int ku, const double _Complex *ab, int ldab, const int *ipiv,
                            double anorm, double *rcond, double _Complex *work, double *rwork, int *info) {
    return zgbcon_ref(norm, n, kl, ku, ab, ldab, ipiv, anorm, rcond, work, rwork, info);
}

/* ===== SPBCON / DPBCON / CPBCON / ZPBCON ===== */
extern int spbcon_ref(char uplo, int n, int kd, const float *ab, int ldab, float anorm, float *rcond, float *work,
                      int *iwork, int *info);
extern int dpbcon_ref(char uplo, int n, int kd, const double *ab, int ldab, double anorm, double *rcond, double *work,
                      int *iwork, int *info);
extern int cpbcon_ref(char uplo, int n, int kd, const float _Complex *ab, int ldab, float anorm, float *rcond,
                      float _Complex *work, float *rwork, int *info);
extern int zpbcon_ref(char uplo, int n, int kd, const double _Complex *ab, int ldab, double anorm, double *rcond,
                      double _Complex *work, double *rwork, int *info);

FBR_EXPORT int cblas_spbcon(char uplo, int n, int kd, const float *ab, int ldab, float anorm, float *rcond, float *work,
                            int *iwork, int *info) {
    return spbcon_ref(uplo, n, kd, ab, ldab, anorm, rcond, work, iwork, info);
}
FBR_EXPORT int cblas_dpbcon(char uplo, int n, int kd, const double *ab, int ldab, double anorm, double *rcond,
                            double *work, int *iwork, int *info) {
    return dpbcon_ref(uplo, n, kd, ab, ldab, anorm, rcond, work, iwork, info);
}
FBR_EXPORT int cblas_cpbcon(char uplo, int n, int kd, const float _Complex *ab, int ldab, float anorm, float *rcond,
                            float _Complex *work, float *rwork, int *info) {
    return cpbcon_ref(uplo, n, kd, ab, ldab, anorm, rcond, work, rwork, info);
}
FBR_EXPORT int cblas_zpbcon(char uplo, int n, int kd, const double _Complex *ab, int ldab, double anorm, double *rcond,
                            double _Complex *work, double *rwork, int *info) {
    return zpbcon_ref(uplo, n, kd, ab, ldab, anorm, rcond, work, rwork, info);
}

/* ===== SGTCON / DGTCON / CGTCON / ZGTCON ===== */
extern int sgtcon_ref(char norm, int n, const float *dl, const float *d, const float *du, const float *du2,
                      const int *ipiv, float anorm, float *rcond, float *work, int *iwork, int *info);
extern int dgtcon_ref(char norm, int n, const double *dl, const double *d, const double *du, const double *du2,
                      const int *ipiv, double anorm, double *rcond, double *work, int *iwork, int *info);
extern int cgtcon_ref(char norm, int n, const float _Complex *dl, const float _Complex *d, const float _Complex *du,
                      const float _Complex *du2, const int *ipiv, float anorm, float *rcond, float _Complex *work,
                      int *info);
extern int zgtcon_ref(char norm, int n, const double _Complex *dl, const double _Complex *d, const double _Complex *du,
                      const double _Complex *du2, const int *ipiv, double anorm, double *rcond, double _Complex *work,
                      int *info);

FBR_EXPORT int cblas_sgtcon(char norm, int n, const float *dl, const float *d, const float *du, const float *du2,
                            const int *ipiv, float anorm, float *rcond, float *work, int *iwork, int *info) {
    return sgtcon_ref(norm, n, dl, d, du, du2, ipiv, anorm, rcond, work, iwork, info);
}
FBR_EXPORT int cblas_dgtcon(char norm, int n, const double *dl, const double *d, const double *du, const double *du2,
                            const int *ipiv, double anorm, double *rcond, double *work, int *iwork, int *info) {
    return dgtcon_ref(norm, n, dl, d, du, du2, ipiv, anorm, rcond, work, iwork, info);
}
FBR_EXPORT int cblas_cgtcon(char norm, int n, const float _Complex *dl, const float _Complex *d,
                            const float _Complex *du, const float _Complex *du2, const int *ipiv, float anorm,
                            float *rcond, float _Complex *work, int *info) {
    return cgtcon_ref(norm, n, dl, d, du, du2, ipiv, anorm, rcond, work, info);
}
FBR_EXPORT int cblas_zgtcon(char norm, int n, const double _Complex *dl, const double _Complex *d,
                            const double _Complex *du, const double _Complex *du2, const int *ipiv, double anorm,
                            double *rcond, double _Complex *work, int *info) {
    return zgtcon_ref(norm, n, dl, d, du, du2, ipiv, anorm, rcond, work, info);
}

/* ===== SPTCON / DPTCON / CPTCON / ZPTCON ===== */
extern int sptcon_ref(int n, const float *d, const float *e, float anorm, float *rcond, float *work, int *info);
extern int dptcon_ref(int n, const double *d, const double *e, double anorm, double *rcond, double *work, int *info);
extern int cptcon_ref(int n, const float *d, const float _Complex *e, float anorm, float *rcond, float *rwork,
                      int *info);
extern int zptcon_ref(int n, const double *d, const double _Complex *e, double anorm, double *rcond, double *rwork,
                      int *info);

FBR_EXPORT int cblas_sptcon(int n, const float *d, const float *e, float anorm, float *rcond, float *work, int *info) {
    return sptcon_ref(n, d, e, anorm, rcond, work, info);
}
FBR_EXPORT int cblas_dptcon(int n, const double *d, const double *e, double anorm, double *rcond, double *work,
                            int *info) {
    return dptcon_ref(n, d, e, anorm, rcond, work, info);
}
FBR_EXPORT int cblas_cptcon(int n, const float *d, const float _Complex *e, float anorm, float *rcond, float *rwork,
                            int *info) {
    return cptcon_ref(n, d, e, anorm, rcond, rwork, info);
}
FBR_EXPORT int cblas_zptcon(int n, const double *d, const double _Complex *e, double anorm, double *rcond,
                            double *rwork, int *info) {
    return zptcon_ref(n, d, e, anorm, rcond, rwork, info);
}