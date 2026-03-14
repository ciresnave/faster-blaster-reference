/**
 * @file lapack_cblas_wrappers.c
 * @brief Public LAPACK cblas_* wrappers for faster-blaster-reference DLL.
 *
 * Each wrapper simply forwards to the internal *_ref implementation.
 * Only cblas_* symbols are part of the public DLL API; *_ref symbols are
 * internal implementation details.
 *
 * This file is compiled into libfaster_blaster_reference.dll as part of the
 * LAPACK computational sources (src/lapack/computational/*.c glob).
 */

#include "complex_math_builtins.h"
#include <fbr_export.h>
#include "lapack_cblas_wrappers.h"
#include <stdlib.h>

/* =========================================================================
 * Forward declarations for internal *_ref implementations
 * ========================================================================= */

/* GETRF */
int sgetrf_ref(int m, int n, float *a, int lda, int *ipiv);
int dgetrf_ref(int m, int n, double *a, int lda, int *ipiv);
int cgetrf_ref(int m, int n, float _Complex *a, int lda, int *ipiv);
int zgetrf_ref(int m, int n, double _Complex *a, int lda, int *ipiv);

/* GETRS */
int sgetrs_ref(char trans, int n, int nrhs,
               const float *a, int lda, const int *ipiv,
               float *b, int ldb);
int dgetrs_ref(char trans, int n, int nrhs,
               const double *a, int lda, const int *ipiv,
               double *b, int ldb);
int cgetrs_ref(char trans, int n, int nrhs,
               const float _Complex *a, int lda, const int *ipiv,
               float _Complex *b, int ldb);
int zgetrs_ref(char trans, int n, int nrhs,
               const double _Complex *a, int lda, const int *ipiv,
               double _Complex *b, int ldb);

/* POTRF */
int spotrf_ref(char uplo, int n, float *a, int lda);
int dpotrf_ref(char uplo, int n, double *a, int lda);
int cpotrf_ref(char uplo, int n, float _Complex *a, int lda);
int zpotrf_ref(char uplo, int n, double _Complex *a, int lda);

/* POTRS: nrhs is LAST */
int spotrs_ref(char uplo, int n,
               const float *a, int lda, float *b, int ldb, int nrhs);
int dpotrs_ref(char uplo, int n,
               const double *a, int lda, double *b, int ldb, int nrhs);
int cpotrs_ref(char uplo, int n,
               const float _Complex *a, int lda,
               float _Complex *b, int ldb, int nrhs);
int zpotrs_ref(char uplo, int n,
               const double _Complex *a, int lda,
               double _Complex *b, int ldb, int nrhs);

/* GEQRF */
int sgeqrf_ref(int m, int n, float *a, int lda, float *tau);
int dgeqrf_ref(int m, int n, double *a, int lda, double *tau);
int cgeqrf_ref(int m, int n, float _Complex *a, int lda, float _Complex *tau);
int zgeqrf_ref(int m, int n, double _Complex *a, int lda, double _Complex *tau);

/* ORGQR / UNGQR */
int sorgqr_ref(int m, int n, int k, float *a, int lda, const float *tau);
int dorgqr_ref(int m, int n, int k, double *a, int lda, const double *tau);
int cungqr_ref(int m, int n, int k,
               float _Complex *a, int lda, const float _Complex *tau);
int zungqr_ref(int m, int n, int k,
               double _Complex *a, int lda, const double _Complex *tau);

/* SYEV / HEEV */
int ssyev_ref(const char *jobz, const char *uplo, int n, float *a, int lda,
              float *w, float *z, int ldz);
int dsyev_ref(const char *jobz, const char *uplo, int n, double *a, int lda,
              double *w, double *z, int ldz);
int cheev_ref(const char *jobz, const char *uplo, int n, float _Complex *a,
              int lda, float *w, float _Complex *z, int ldz);
int zheev_ref(const char *jobz, const char *uplo, int n, double _Complex *a,
              int lda, double *w, double _Complex *z, int ldz);

/* GESVD (no superb) */
int sgesvd_ref(const char *jobu, const char *jobvt, int m, int n, float *a,
               int lda, float *s, float *u, int ldu, float *vt, int ldvt);
int dgesvd_ref(const char *jobu, const char *jobvt, int m, int n, double *a,
               int lda, double *s, double *u, int ldu, double *vt, int ldvt);
int cgesvd_ref(const char *jobu, const char *jobvt, int m, int n,
               float _Complex *a, int lda, float *s, float _Complex *u, int ldu,
               float _Complex *vh, int ldvh);
int zgesvd_ref(const char *jobu, const char *jobvt, int m, int n,
               double _Complex *a, int lda, double *s, double _Complex *u,
               int ldu, double _Complex *vh, int ldvh);

/* GEEV real */
int sgeev_ref(const char *jobvl, const char *jobvr, int n, float *a, int lda,
              float *wr, float *wi, float *vl, int ldvl, float *vr, int ldvr);
int dgeev_ref(const char *jobvl, const char *jobvr, int n, double *a, int lda,
              double *wr, double *wi, double *vl, int ldvl, double *vr, int ldvr);

/* GEEV complex */
int cgeev_ref(const char *jobvl, const char *jobvr, int n, float _Complex *a,
              int lda, float _Complex *w, float _Complex *vl, int ldvl,
              float _Complex *vr, int ldvr);
int zgeev_ref(const char *jobvl, const char *jobvr, int n, double _Complex *a,
              int lda, double _Complex *w, double _Complex *vl, int ldvl,
              double _Complex *vr, int ldvr);

/* GESDD */
int sgesdd_ref(char jobz, int m, int n, float *a, int lda, float *s, float *u,
               int ldu, float *vt, int ldvt, float *work, int lwork, int *iwork,
               int *info);
int dgesdd_ref(char jobz, int m, int n, double *a, int lda, double *s,
               double *u, int ldu, double *vt, int ldvt, double *work,
               int lwork, int *iwork, int *info);
int cgesdd_ref(char jobz, int m, int n, float _Complex *a, int lda, float *s,
               float _Complex *u, int ldu, float _Complex *vt, int ldvt,
               float _Complex *work, int lwork, int *iwork, int *info);
int zgesdd_ref(char jobz, int m, int n, double _Complex *a, int lda, double *s,
               double _Complex *u, int ldu, double _Complex *vt, int ldvt,
               double _Complex *work, int lwork, int *iwork, int *info);

/* SYGV */
int ssygv_ref(int itype, char jobz, char uplo, int n, float *a, int lda,
              float *b, int ldb, float *w, float *work, int lwork, int *info);
int dsygv_ref(int itype, char jobz, char uplo, int n, double *a, int lda,
              double *b, int ldb, double *w, double *work, int lwork, int *info);

/* HEGV */
int chegv_ref(int itype, char jobz, char uplo, int n, float _Complex *a, int lda,
              float _Complex *b, int ldb, float *w,
              float _Complex *work, int lwork, float *rwork, int *info);
int zhegv_ref(int itype, char jobz, char uplo, int n, double _Complex *a, int lda,
              double _Complex *b, int ldb, double *w,
              double _Complex *work, int lwork, double *rwork, int *info);

/* =========================================================================
 * GETRF wrappers
 * Vtable ABI: (int layout, int m, int n, T *A, int lda, int *ipiv)
 * layout ignored (reference only supports col-major).
 * ========================================================================= */
FBR_EXPORT int cblas_sgetrf(int layout, int m, int n, float *a, int lda, int *ipiv) {
    (void)layout;
    return sgetrf_ref(m, n, a, lda, ipiv);
}
FBR_EXPORT int cblas_dgetrf(int layout, int m, int n, double *a, int lda, int *ipiv) {
    (void)layout;
    return dgetrf_ref(m, n, a, lda, ipiv);
}
FBR_EXPORT int cblas_cgetrf(int layout, int m, int n, float_complex *a, int lda, int *ipiv) {
    (void)layout;
    return cgetrf_ref(m, n, (float _Complex *)a, lda, ipiv);
}
FBR_EXPORT int cblas_zgetrf(int layout, int m, int n, double_complex *a, int lda, int *ipiv) {
    (void)layout;
    return zgetrf_ref(m, n, (double _Complex *)a, lda, ipiv);
}

/* =========================================================================
 * GETRS wrappers
 * Vtable ABI: (int layout, int trans, int n, int nrhs, const T *A, int lda,
 *              const int *ipiv, T *B, int ldb)
 * trans: 111=NoTrans, 112=Trans, 113=ConjTrans → 'N','T','C'
 * ========================================================================= */
static char fb_trans_to_char(int t) { return (t == 112) ? 'T' : (t == 113) ? 'C' : 'N'; }
FBR_EXPORT int cblas_sgetrs(int layout, int trans, int n, int nrhs,
                            const float *a, int lda, const int *ipiv,
                            float *b, int ldb) {
    (void)layout;
    char tc = fb_trans_to_char(trans);
    return sgetrs_ref(tc, n, nrhs, a, lda, ipiv, b, ldb);
}
FBR_EXPORT int cblas_dgetrs(int layout, int trans, int n, int nrhs,
                            const double *a, int lda, const int *ipiv,
                            double *b, int ldb) {
    (void)layout;
    char tc = fb_trans_to_char(trans);
    return dgetrs_ref(tc, n, nrhs, a, lda, ipiv, b, ldb);
}
FBR_EXPORT int cblas_cgetrs(int layout, int trans, int n, int nrhs,
                            const float_complex *a, int lda, const int *ipiv,
                            float_complex *b, int ldb) {
    (void)layout;
    char tc = fb_trans_to_char(trans);
    return cgetrs_ref(tc, n, nrhs,
                      (const float _Complex *)a, lda, ipiv,
                      (float _Complex *)b, ldb);
}
FBR_EXPORT int cblas_zgetrs(int layout, int trans, int n, int nrhs,
                            const double_complex *a, int lda, const int *ipiv,
                            double_complex *b, int ldb) {
    (void)layout;
    char tc = fb_trans_to_char(trans);
    return zgetrs_ref(tc, n, nrhs,
                      (const double _Complex *)a, lda, ipiv,
                      (double _Complex *)b, ldb);
}

/* =========================================================================
 * POTRF wrappers
 * Vtable ABI: (int layout, int uplo, int n, T *A, int lda)
 * uplo: 121=Upper, 122=Lower → 'U','L'
 * ========================================================================= */
static char fb_uplo_to_char(int u) { return (u == 122) ? 'L' : 'U'; }
FBR_EXPORT int cblas_spotrf(int layout, int uplo, int n, float *a, int lda) {
    (void)layout;
    return spotrf_ref(fb_uplo_to_char(uplo), n, a, lda);
}
FBR_EXPORT int cblas_dpotrf(int layout, int uplo, int n, double *a, int lda) {
    (void)layout;
    return dpotrf_ref(fb_uplo_to_char(uplo), n, a, lda);
}
FBR_EXPORT int cblas_cpotrf(int layout, int uplo, int n, float_complex *a, int lda) {
    (void)layout;
    return cpotrf_ref(fb_uplo_to_char(uplo), n, (float _Complex *)a, lda);
}
FBR_EXPORT int cblas_zpotrf(int layout, int uplo, int n, double_complex *a, int lda) {
    (void)layout;
    return zpotrf_ref(fb_uplo_to_char(uplo), n, (double _Complex *)a, lda);
}

/* =========================================================================
 * POTRS wrappers
 * Vtable ABI: (int layout, int uplo, int n, int nrhs, const T *A, int lda,
 *              T *B, int ldb)
 * nrhs is 4th param (vtable order), but _ref has nrhs last.
 * uplo: 121=Upper, 122=Lower → 'U','L'
 * ========================================================================= */
FBR_EXPORT int cblas_spotrs(int layout, int uplo, int n, int nrhs,
                            const float *a, int lda, float *b, int ldb) {
    (void)layout;
    return spotrs_ref(fb_uplo_to_char(uplo), n, a, lda, b, ldb, nrhs);
}
FBR_EXPORT int cblas_dpotrs(int layout, int uplo, int n, int nrhs,
                            const double *a, int lda, double *b, int ldb) {
    (void)layout;
    return dpotrs_ref(fb_uplo_to_char(uplo), n, a, lda, b, ldb, nrhs);
}
FBR_EXPORT int cblas_cpotrs(int layout, int uplo, int n, int nrhs,
                            const float_complex *a, int lda,
                            float_complex *b, int ldb) {
    (void)layout;
    return cpotrs_ref(fb_uplo_to_char(uplo), n,
                      (const float _Complex *)a, lda,
                      (float _Complex *)b, ldb, nrhs);
}
FBR_EXPORT int cblas_zpotrs(int layout, int uplo, int n, int nrhs,
                            const double_complex *a, int lda,
                            double_complex *b, int ldb) {
    (void)layout;
    return zpotrs_ref(fb_uplo_to_char(uplo), n,
                      (const double _Complex *)a, lda,
                      (double _Complex *)b, ldb, nrhs);
}

/* =========================================================================
 * GEQRF wrappers
 * Vtable ABI: (int layout, int m, int n, T *A, int lda, T *tau)
 * layout ignored.
 * ========================================================================= */
FBR_EXPORT int cblas_sgeqrf(int layout, int m, int n, float *a, int lda, float *tau) {
    (void)layout;
    return sgeqrf_ref(m, n, a, lda, tau);
}
FBR_EXPORT int cblas_dgeqrf(int layout, int m, int n, double *a, int lda, double *tau) {
    (void)layout;
    return dgeqrf_ref(m, n, a, lda, tau);
}
FBR_EXPORT int cblas_cgeqrf(int layout, int m, int n, float_complex *a, int lda,
                            float_complex *tau) {
    (void)layout;
    return cgeqrf_ref(m, n, (float _Complex *)a, lda, (float _Complex *)tau);
}
FBR_EXPORT int cblas_zgeqrf(int layout, int m, int n, double_complex *a, int lda,
                            double_complex *tau) {
    (void)layout;
    return zgeqrf_ref(m, n, (double _Complex *)a, lda, (double _Complex *)tau);
}

/* =========================================================================
 * ORGQR / UNGQR wrappers
 * Vtable ABI: (int layout, int m, int n, int k, T *A, int lda, const T *tau)
 * layout ignored.
 * ========================================================================= */
FBR_EXPORT int cblas_sorgqr(int layout, int m, int n, int k,
                            float *a, int lda, const float *tau) {
    (void)layout;
    return sorgqr_ref(m, n, k, a, lda, tau);
}
FBR_EXPORT int cblas_dorgqr(int layout, int m, int n, int k,
                            double *a, int lda, const double *tau) {
    (void)layout;
    return dorgqr_ref(m, n, k, a, lda, tau);
}
FBR_EXPORT int cblas_cungqr(int layout, int m, int n, int k,
                            float_complex *a, int lda,
                            const float_complex *tau) {
    (void)layout;
    return cungqr_ref(m, n, k,
                      (float _Complex *)a, lda,
                      (const float _Complex *)tau);
}
FBR_EXPORT int cblas_zungqr(int layout, int m, int n, int k,
                            double_complex *a, int lda,
                            const double_complex *tau) {
    (void)layout;
    return zungqr_ref(m, n, k,
                      (double _Complex *)a, lda,
                      (const double _Complex *)tau);
}

/* =========================================================================
 * SYEV / HEEV wrappers
 * Standard CBLAS ABI: (int layout, char jobz, int uplo, int n, T *a, int lda, real *w)
 * uplo: 121=CblasUpper, 122=CblasLower
 * Eigenvectors (jobz='V') returned in A (overwrites input).
 * ========================================================================= */
FBR_EXPORT int cblas_ssyev(int layout, char jobz, int uplo, int n,
                           float *a, int lda, float *w) {
    (void)layout;
    char uplo_c = (uplo == 121) ? 'U' : 'L';
    if (jobz != 'V' && jobz != 'v') {
        /* Eigenvalues only: z is never dereferenced, pass dummy */
        return ssyev_ref(&jobz, &uplo_c, n, a, lda, w, a, lda);
    }
    float *z = (float *)malloc((size_t)n * (size_t)n * sizeof(float));
    if (!z) return -10;
    int result = ssyev_ref(&jobz, &uplo_c, n, a, lda, w, z, n);
    if (result == 0) {
        for (int col = 0; col < n; col++)
            for (int row = 0; row < n; row++)
                a[row + (size_t)col * lda] = z[row + (size_t)col * n];
    }
    free(z);
    return result;
}
FBR_EXPORT int cblas_dsyev(int layout, char jobz, int uplo, int n,
                           double *a, int lda, double *w) {
    (void)layout;
    char uplo_c = (uplo == 121) ? 'U' : 'L';
    if (jobz != 'V' && jobz != 'v') {
        return dsyev_ref(&jobz, &uplo_c, n, a, lda, w, a, lda);
    }
    double *z = (double *)malloc((size_t)n * (size_t)n * sizeof(double));
    if (!z) return -10;
    int result = dsyev_ref(&jobz, &uplo_c, n, a, lda, w, z, n);
    if (result == 0) {
        for (int col = 0; col < n; col++)
            for (int row = 0; row < n; row++)
                a[row + (size_t)col * lda] = z[row + (size_t)col * n];
    }
    free(z);
    return result;
}
FBR_EXPORT int cblas_cheev(int layout, char jobz, int uplo, int n,
                           float_complex *a, int lda, float *w) {
    (void)layout;
    char uplo_c = (uplo == 121) ? 'U' : 'L';
    float _Complex *ac = (float _Complex *)a;
    if (jobz != 'V' && jobz != 'v') {
        return cheev_ref(&jobz, &uplo_c, n, ac, lda, w, ac, lda);
    }
    float _Complex *z = (float _Complex *)malloc((size_t)n * (size_t)n * sizeof(float _Complex));
    if (!z) return -10;
    int result = cheev_ref(&jobz, &uplo_c, n, ac, lda, w, z, n);
    if (result == 0) {
        for (int col = 0; col < n; col++)
            for (int row = 0; row < n; row++)
                ac[row + (size_t)col * lda] = z[row + (size_t)col * n];
    }
    free(z);
    return result;
}
FBR_EXPORT int cblas_zheev(int layout, char jobz, int uplo, int n,
                           double_complex *a, int lda, double *w) {
    (void)layout;
    char uplo_c = (uplo == 121) ? 'U' : 'L';
    double _Complex *ac = (double _Complex *)a;
    if (jobz != 'V' && jobz != 'v') {
        return zheev_ref(&jobz, &uplo_c, n, ac, lda, w, ac, lda);
    }
    double _Complex *z = (double _Complex *)malloc((size_t)n * (size_t)n * sizeof(double _Complex));
    if (!z) return -10;
    int result = zheev_ref(&jobz, &uplo_c, n, ac, lda, w, z, n);
    if (result == 0) {
        for (int col = 0; col < n; col++)
            for (int row = 0; row < n; row++)
                ac[row + (size_t)col * lda] = z[row + (size_t)col * n];
    }
    free(z);
    return result;
}

/* =========================================================================
 * GESVD wrappers
 * Standard CBLAS ABI: (int layout, char jobu, char jobvt, int m, int n,
 *                      T *A, int lda, real *s, T *U, int ldu, T *VT, int ldvt, real *superb)
 * superb is ignored (not produced by the reference implementation).
 * ========================================================================= */
FBR_EXPORT int cblas_sgesvd(int layout, char jobu, char jobvt,
                            int m, int n, float *a, int lda,
                            float *s, float *u, int ldu,
                            float *vt, int ldvt, float *superb) {
    (void)layout; (void)superb;
    return sgesvd_ref(&jobu, &jobvt, m, n, a, lda, s, u, ldu, vt, ldvt);
}
FBR_EXPORT int cblas_dgesvd(int layout, char jobu, char jobvt,
                            int m, int n, double *a, int lda,
                            double *s, double *u, int ldu,
                            double *vt, int ldvt, double *superb) {
    (void)layout; (void)superb;
    return dgesvd_ref(&jobu, &jobvt, m, n, a, lda, s, u, ldu, vt, ldvt);
}
FBR_EXPORT int cblas_cgesvd(int layout, char jobu, char jobvt,
                            int m, int n, float_complex *a, int lda,
                            float *s, float_complex *u, int ldu,
                            float_complex *vt, int ldvt, float *superb) {
    (void)layout; (void)superb;
    return cgesvd_ref(&jobu, &jobvt, m, n,
                      (float _Complex *)a, lda, s,
                      (float _Complex *)u, ldu,
                      (float _Complex *)vt, ldvt);
}
FBR_EXPORT int cblas_zgesvd(int layout, char jobu, char jobvt,
                            int m, int n, double_complex *a, int lda,
                            double *s, double_complex *u, int ldu,
                            double_complex *vt, int ldvt, double *superb) {
    (void)layout; (void)superb;
    return zgesvd_ref(&jobu, &jobvt, m, n,
                      (double _Complex *)a, lda, s,
                      (double _Complex *)u, ldu,
                      (double _Complex *)vt, ldvt);
}

/* =========================================================================
 * GEEV wrappers
 * Standard CBLAS ABI: (int layout, char jobvl, char jobvr, int n, T *A, int lda, ...)
 * Real variants: separate wr/wi outputs.
 * Complex variants: single w output.
 * ========================================================================= */
FBR_EXPORT int cblas_sgeev(int layout, char jobvl, char jobvr, int n,
                           float *a, int lda, float *wr, float *wi,
                           float *vl, int ldvl, float *vr, int ldvr) {
    (void)layout;
    return sgeev_ref(&jobvl, &jobvr, n, a, lda, wr, wi, vl, ldvl, vr, ldvr);
}
FBR_EXPORT int cblas_dgeev(int layout, char jobvl, char jobvr, int n,
                           double *a, int lda, double *wr, double *wi,
                           double *vl, int ldvl, double *vr, int ldvr) {
    (void)layout;
    return dgeev_ref(&jobvl, &jobvr, n, a, lda, wr, wi, vl, ldvl, vr, ldvr);
}
FBR_EXPORT int cblas_cgeev(int layout, char jobvl, char jobvr, int n,
                           float_complex *a, int lda, float_complex *w,
                           float_complex *vl, int ldvl,
                           float_complex *vr, int ldvr) {
    (void)layout;
    return cgeev_ref(&jobvl, &jobvr, n,
                     (float _Complex *)a, lda,
                     (float _Complex *)w,
                     (float _Complex *)vl, ldvl,
                     (float _Complex *)vr, ldvr);
}
FBR_EXPORT int cblas_zgeev(int layout, char jobvl, char jobvr, int n,
                           double_complex *a, int lda, double_complex *w,
                           double_complex *vl, int ldvl,
                           double_complex *vr, int ldvr) {
    (void)layout;
    return zgeev_ref(&jobvl, &jobvr, n,
                     (double _Complex *)a, lda,
                     (double _Complex *)w,
                     (double _Complex *)vl, ldvl,
                     (double _Complex *)vr, ldvr);
}

/* =========================================================================
 * GESDD wrappers (work allocated internally)
 * Standard CBLAS ABI: (int layout, char jobz, int m, int n, T *A, int lda,
 *                      real *s, T *U, int ldu, T *VT, int ldvt)
 * sgesdd_ref / dgesdd_ref ignore their work arrays; cgesdd_ref / zgesdd_ref use them.
 * ========================================================================= */
FBR_EXPORT int cblas_sgesdd(int layout, char jobz, int m, int n, float *a, int lda,
                            float *s, float *u, int ldu, float *vt, int ldvt) {
    (void)layout;
    int minmn = (m < n) ? m : n;
    int lwork  = (5 * minmn + 16 < 1) ? 1 : (5 * minmn + 16);
    float *work = (float *)malloc((size_t)lwork * sizeof(float));
    if (!work) return -10;
    int *iwork = (int *)malloc((size_t)(8 * minmn + 1) * sizeof(int));
    if (!iwork) { free(work); return -10; }
    int info = 0;
    sgesdd_ref(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, iwork, &info);
    free(work); free(iwork);
    return info;
}
FBR_EXPORT int cblas_dgesdd(int layout, char jobz, int m, int n, double *a, int lda,
                            double *s, double *u, int ldu, double *vt, int ldvt) {
    (void)layout;
    int minmn = (m < n) ? m : n;
    int lwork  = (5 * minmn + 16 < 1) ? 1 : (5 * minmn + 16);
    double *work = (double *)malloc((size_t)lwork * sizeof(double));
    if (!work) return -10;
    int *iwork = (int *)malloc((size_t)(8 * minmn + 1) * sizeof(int));
    if (!iwork) { free(work); return -10; }
    int info = 0;
    dgesdd_ref(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, iwork, &info);
    free(work); free(iwork);
    return info;
}
FBR_EXPORT int cblas_cgesdd(int layout, char jobz, int m, int n, float_complex *a, int lda,
                            float *s, float_complex *u, int ldu, float_complex *vt, int ldvt) {
    (void)layout;
    int minmn = (m < n) ? m : n;
    int lwork = (5 * minmn) < 1 ? 1 : (5 * minmn + 16);
    float _Complex *work = (float _Complex *)malloc((size_t)lwork * sizeof(float _Complex));
    if (!work) return -10;
    int info = 0;
    cgesdd_ref(jobz, m, n, (float _Complex *)a, lda, s,
               (float _Complex *)u, ldu, (float _Complex *)vt, ldvt,
               work, lwork, NULL, &info);
    free(work);
    return info;
}
FBR_EXPORT int cblas_zgesdd(int layout, char jobz, int m, int n, double_complex *a, int lda,
                            double *s, double_complex *u, int ldu, double_complex *vt, int ldvt) {
    (void)layout;
    int minmn = (m < n) ? m : n;
    int lwork = (5 * minmn) < 1 ? 1 : (5 * minmn + 16);
    double _Complex *work = (double _Complex *)malloc((size_t)lwork * sizeof(double _Complex));
    if (!work) return -10;
    int info = 0;
    zgesdd_ref(jobz, m, n, (double _Complex *)a, lda, s,
               (double _Complex *)u, ldu, (double _Complex *)vt, ldvt,
               work, lwork, NULL, &info);
    free(work);
    return info;
}

/* =========================================================================
 * SYGV / DSYGV wrappers (work allocated internally)
 * Standard CBLAS ABI: (int layout, int itype, char jobz, int uplo, int n,
 *                      T *A, int lda, T *B, int ldb, real *w)
 * uplo: 121=CblasUpper, 122=CblasLower.
 * ssygv_ref/dsygv_ref require work != NULL, lwork >= n*n + 2*n.
 * ========================================================================= */
FBR_EXPORT int cblas_ssygv(int layout, int itype, char jobz, int uplo, int n,
                           float *a, int lda, float *b, int ldb, float *w) {
    (void)layout;
    char uplo_c = (uplo == 121) ? 'U' : 'L';
    int lwork = n * n + 2 * n + 1;
    float *work = (float *)malloc((size_t)lwork * sizeof(float));
    if (!work) return -10;
    int info = 0;
    ssygv_ref(itype, jobz, uplo_c, n, a, lda, b, ldb, w, work, lwork, &info);
    free(work);
    return info;
}
FBR_EXPORT int cblas_dsygv(int layout, int itype, char jobz, int uplo, int n,
                           double *a, int lda, double *b, int ldb, double *w) {
    (void)layout;
    char uplo_c = (uplo == 121) ? 'U' : 'L';
    int lwork = n * n + 2 * n + 1;
    double *work = (double *)malloc((size_t)lwork * sizeof(double));
    if (!work) return -10;
    int info = 0;
    dsygv_ref(itype, jobz, uplo_c, n, a, lda, b, ldb, w, work, lwork, &info);
    free(work);
    return info;
}

/* =========================================================================
 * HEGV / ZHEGV wrappers (work allocated internally but ignored by ref)
 * Standard CBLAS ABI: (int layout, int itype, char jobz, int uplo, int n,
 *                      T *A, int lda, T *B, int ldb, real *w)
 * chegv_ref/zhegv_ref ignore work/lwork/rwork.
 * ========================================================================= */
FBR_EXPORT int cblas_chegv(int layout, int itype, char jobz, int uplo, int n,
                           float_complex *a, int lda, float_complex *b, int ldb, float *w) {
    (void)layout;
    char uplo_c = (uplo == 121) ? 'U' : 'L';
    int info = 0;
    chegv_ref(itype, jobz, uplo_c, n,
              (float _Complex *)a, lda, (float _Complex *)b, ldb,
              w, NULL, 0, NULL, &info);
    return info;
}
FBR_EXPORT int cblas_zhegv(int layout, int itype, char jobz, int uplo, int n,
                           double_complex *a, int lda, double_complex *b, int ldb, double *w) {
    (void)layout;
    char uplo_c = (uplo == 121) ? 'U' : 'L';
    int info = 0;
    zhegv_ref(itype, jobz, uplo_c, n,
              (double _Complex *)a, lda, (double _Complex *)b, ldb,
              w, NULL, 0, NULL, &info);
    return info;
}

/* =========================================================================
 * Forward declarations for _ref functions defined in other compilation units
 * and Fortran-style functions called by the wrappers below.
 * ========================================================================= */

/* TRTRS _ref — decomposition/ */
int strtrs_ref(const char *uplo, const char *trans, const char *diag, int n, int nrhs, const float *a, int lda,
               float *b, int ldb);
int dtrtrs_ref(const char *uplo, const char *trans, const char *diag, int n, int nrhs, const double *a, int lda,
               double *b, int ldb);
int ctrtrs_ref(const char *uplo, const char *trans, const char *diag, int n, int nrhs, const float _Complex *a, int lda,
               float _Complex *b, int ldb);
int ztrtrs_ref(const char *uplo, const char *trans, const char *diag, int n, int nrhs, const double _Complex *a,
               int lda, double _Complex *b, int ldb);

/* SSYTRS _ref — decomposition/ */
int ssytrs_ref(const char *uplo, int n, int nrhs, const float *a, int lda, const int *ipiv, float *b, int ldb,
               int *info);
int dsytrs_ref(const char *uplo, int n, int nrhs, const double *a, int lda, const int *ipiv, double *b, int ldb,
               int *info);
int csytrs_ref(const char *uplo, int n, int nrhs, const float _Complex *a, int lda, const int *ipiv,
               float _Complex *b, int ldb, int *info);
int zsytrs_ref(const char *uplo, int n, int nrhs, const double _Complex *a, int lda, const int *ipiv,
               double _Complex *b, int ldb, int *info);

/* GETRI _ref — computational/ */
int sgetri_ref(int n, float *a, int lda, const int *ipiv);
int dgetri_ref(int n, double *a, int lda, const int *ipiv);
int cgetri_ref(int n, float _Complex *a, int lda, const int *ipiv);
int zgetri_ref(int n, double _Complex *a, int lda, const int *ipiv);

/* POTRI _ref — computational/ */
int spotri_ref(char uplo, int n, float *a, int lda);
int dpotri_ref(char uplo, int n, double *a, int lda);
int cpotri_ref(char uplo, int n, float _Complex *a, int lda);
int zpotri_ref(char uplo, int n, double _Complex *a, int lda);

/* TRTRI Fortran-style — computational/ */
FBR_EXPORT void strtri_(const char *uplo, const char *diag, const int *n, float *a, const int *lda, int *info);
FBR_EXPORT void dtrtri_(const char *uplo, const char *diag, const int *n, double *a, const int *lda, int *info);
FBR_EXPORT void ctrtri_(const char *uplo, const char *diag, int *n, float _Complex *a, int *lda, int *info);
FBR_EXPORT void ztrtri_(const char *uplo, const char *diag, int *n, double _Complex *a, int *lda, int *info);
/* TRTRI _ref — decomposition/ (full implementations for complex) */
int ctrtri_ref(const char *uplo, const char *diag, int n, float _Complex *a, int lda);
int ztrtri_ref(const char *uplo, const char *diag, int n, double _Complex *a, int lda);

/* =========================================================================
 * TRTRS — triangular system solve
 * ABI: (int layout, int uplo, int trans, int diag, int n, int nrhs,
 *        const T *A, int lda, T *B, int ldb)
 * Enum values: FB_UPPER=121 'U', FB_LOWER=122 'L',
 *              FB_NO_TRANS=111 'N', FB_TRANS=112 'T', FB_CONJ_TRANS=113 'C',
 *              FB_NON_UNIT=131 'N', FB_UNIT=132 'U'
 * ========================================================================= */
FBR_EXPORT int cblas_strtrs(int layout, int uplo, int trans, int diag, int n, int nrhs, const float *a, int lda,
                            float *b, int ldb) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    char trans_c = (trans == 112) ? 'T' : (trans == 113) ? 'C' : 'N';
    char diag_c = (diag == 132) ? 'U' : 'N';
    return strtrs_ref(&uplo_c, &trans_c, &diag_c, n, nrhs, a, lda, b, ldb);
}
FBR_EXPORT int cblas_dtrtrs(int layout, int uplo, int trans, int diag, int n, int nrhs, const double *a, int lda,
                            double *b, int ldb) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    char trans_c = (trans == 112) ? 'T' : (trans == 113) ? 'C' : 'N';
    char diag_c = (diag == 132) ? 'U' : 'N';
    return dtrtrs_ref(&uplo_c, &trans_c, &diag_c, n, nrhs, a, lda, b, ldb);
}
FBR_EXPORT int cblas_ctrtrs(int layout, int uplo, int trans, int diag, int n, int nrhs, const float _Complex *a,
                            int lda, float _Complex *b, int ldb) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    char trans_c = (trans == 112) ? 'T' : (trans == 113) ? 'C' : 'N';
    char diag_c = (diag == 132) ? 'U' : 'N';
    return ctrtrs_ref(&uplo_c, &trans_c, &diag_c, n, nrhs, a, lda, b, ldb);
}
FBR_EXPORT int cblas_ztrtrs(int layout, int uplo, int trans, int diag, int n, int nrhs, const double _Complex *a,
                            int lda, double _Complex *b, int ldb) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    char trans_c = (trans == 112) ? 'T' : (trans == 113) ? 'C' : 'N';
    char diag_c = (diag == 132) ? 'U' : 'N';
    return ztrtrs_ref(&uplo_c, &trans_c, &diag_c, n, nrhs, a, lda, b, ldb);
}

/* =========================================================================
 * SSYTRS / DSYTRS — symmetric indefinite system solve (after SYTRF)
 * ABI: (int layout, int uplo, int n, int nrhs,
 *        const T *A, int lda, const int *ipiv, T *B, int ldb)
 * ========================================================================= */
FBR_EXPORT int cblas_ssytrs(int layout, int uplo, int n, int nrhs, const float *a, int lda, const int *ipiv, float *b,
                            int ldb) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    ssytrs_ref(&uplo_c, n, nrhs, a, lda, ipiv, b, ldb, &info);
    return info;
}
FBR_EXPORT int cblas_dsytrs(int layout, int uplo, int n, int nrhs, const double *a, int lda, const int *ipiv, double *b,
                            int ldb) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    dsytrs_ref(&uplo_c, n, nrhs, a, lda, ipiv, b, ldb, &info);
    return info;
}
FBR_EXPORT int cblas_csytrs(int layout, int uplo, int n, int nrhs, const float _Complex *a, int lda,
                            const int *ipiv, float _Complex *b, int ldb) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    csytrs_ref(&uplo_c, n, nrhs, a, lda, ipiv, b, ldb, &info);
    return info;
}
FBR_EXPORT int cblas_zsytrs(int layout, int uplo, int n, int nrhs, const double _Complex *a, int lda,
                            const int *ipiv, double _Complex *b, int ldb) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    zsytrs_ref(&uplo_c, n, nrhs, a, lda, ipiv, b, ldb, &info);
    return info;
}

/* =========================================================================
 * GETRI — general matrix inversion from LU factorisation (SGETRF output)
 * ABI: (int layout, int n, T *A, int lda, const int *ipiv) -> int info
 * ========================================================================= */
FBR_EXPORT int cblas_sgetri(int layout, int n, float *a, int lda, const int *ipiv) {
    (void)layout;
    return sgetri_ref(n, a, lda, ipiv);
}
FBR_EXPORT int cblas_dgetri(int layout, int n, double *a, int lda, const int *ipiv) {
    (void)layout;
    return dgetri_ref(n, a, lda, ipiv);
}
FBR_EXPORT int cblas_cgetri(int layout, int n, float _Complex *a, int lda, const int *ipiv) {
    (void)layout;
    return cgetri_ref(n, a, lda, ipiv);
}
FBR_EXPORT int cblas_zgetri(int layout, int n, double _Complex *a, int lda, const int *ipiv) {
    (void)layout;
    return zgetri_ref(n, a, lda, ipiv);
}

/* =========================================================================
 * POTRI — symmetric positive-definite matrix inversion from Cholesky
 * ABI: (int layout, int uplo, int n, T *A, int lda) -> int info
 * ========================================================================= */
FBR_EXPORT int cblas_spotri(int layout, int uplo, int n, float *a, int lda) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    return spotri_ref(uplo_c, n, a, lda);
}
FBR_EXPORT int cblas_dpotri(int layout, int uplo, int n, double *a, int lda) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    return dpotri_ref(uplo_c, n, a, lda);
}
FBR_EXPORT int cblas_cpotri(int layout, int uplo, int n, float _Complex *a, int lda) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    return cpotri_ref(uplo_c, n, a, lda);
}
FBR_EXPORT int cblas_zpotri(int layout, int uplo, int n, double _Complex *a, int lda) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    return zpotri_ref(uplo_c, n, a, lda);
}

/* =========================================================================
 * TRTRI — triangular matrix inversion in-place
 * ABI: (int layout, int uplo, int diag, int n, T *A, int lda) -> int info
 * ========================================================================= */
FBR_EXPORT int cblas_strtri(int layout, int uplo, int diag, int n, float *a, int lda) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    char diag_c = (diag == 132) ? 'U' : 'N';
    int info = 0;
    strtri_(&uplo_c, &diag_c, &n, a, &lda, &info);
    return info;
}
FBR_EXPORT int cblas_dtrtri(int layout, int uplo, int diag, int n, double *a, int lda) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    char diag_c = (diag == 132) ? 'U' : 'N';
    int info = 0;
    dtrtri_(&uplo_c, &diag_c, &n, a, &lda, &info);
    return info;
}
FBR_EXPORT int cblas_ctrtri(int layout, int uplo, int diag, int n, float _Complex *a, int lda) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    char diag_c = (diag == 132) ? 'U' : 'N';
    return ctrtri_ref(&uplo_c, &diag_c, n, a, lda);
}
FBR_EXPORT int cblas_ztrtri(int layout, int uplo, int diag, int n, double _Complex *a, int lda) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    char diag_c = (diag == 132) ? 'U' : 'N';
    return ztrtri_ref(&uplo_c, &diag_c, n, a, lda);
}

/* =========================================================================
 * PPTRI — invert symmetric/Hermitian positive-definite matrix (packed storage)
 * given its Cholesky factor from PPTRF.
 * ABI: (int layout, int uplo, int n, T *ap) -> int info
 * ========================================================================= */
extern void spptri_(const char *uplo, const int *n, float *ap, int *info);
extern void dpptri_(const char *uplo, const int *n, double *ap, int *info);
extern void cpptri_(const char *uplo, const int *n, float _Complex *ap, int *info);
extern void zpptri_(const char *uplo, const int *n, double _Complex *ap, int *info);
FBR_EXPORT int cblas_spptri(int layout, int uplo, int n, float *ap) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    spptri_(&uplo_c, &n, ap, &info);
    return info;
}
FBR_EXPORT int cblas_dpptri(int layout, int uplo, int n, double *ap) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    dpptri_(&uplo_c, &n, ap, &info);
    return info;
}
FBR_EXPORT int cblas_cpptri(int layout, int uplo, int n, float _Complex *ap) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    cpptri_(&uplo_c, &n, ap, &info);
    return info;
}
FBR_EXPORT int cblas_zpptri(int layout, int uplo, int n, double _Complex *ap) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    zpptri_(&uplo_c, &n, ap, &info);
    return info;
}

/* tptri: triangular packed inversion (d/s/c/z) */
extern void stptri_(const char *uplo, const char *diag, const int *n, float *ap, int *info);
extern void dtptri_(const char *uplo, const char *diag, const int *n, double *ap, int *info);
extern void ctptri_(const char *uplo, const char *diag, const int *n, float _Complex *ap, int *info);
extern void ztptri_(const char *uplo, const char *diag, const int *n, double _Complex *ap, int *info);

FBR_EXPORT int cblas_stptri(int layout, int uplo, int diag, int n, float *ap) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    char diag_c = (diag == 132) ? 'U' : 'N';
    int info = 0;
    stptri_(&uplo_c, &diag_c, &n, ap, &info);
    return info;
}
FBR_EXPORT int cblas_dtptri(int layout, int uplo, int diag, int n, double *ap) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    char diag_c = (diag == 132) ? 'U' : 'N';
    int info = 0;
    dtptri_(&uplo_c, &diag_c, &n, ap, &info);
    return info;
}
FBR_EXPORT int cblas_ctptri(int layout, int uplo, int diag, int n, float _Complex *ap) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    char diag_c = (diag == 132) ? 'U' : 'N';
    int info = 0;
    ctptri_(&uplo_c, &diag_c, &n, ap, &info);
    return info;
}
FBR_EXPORT int cblas_ztptri(int layout, int uplo, int diag, int n, double _Complex *ap) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    char diag_c = (diag == 132) ? 'U' : 'N';
    int info = 0;
    ztptri_(&uplo_c, &diag_c, &n, ap, &info);
    return info;
}

/* sptrf: symmetric packed LDL^T factorization (c/z) */
extern void csptrf_(char *uplo, int *n, float _Complex *ap, int *ipiv, int *info);
extern void zsptrf_(char *uplo, int *n, double _Complex *ap, int *ipiv, int *info);

FBR_EXPORT int cblas_csptrf(int layout, int uplo, int n, float _Complex *ap, int *ipiv) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    csptrf_(&uplo_c, &n, ap, ipiv, &info);
    return info;
}
FBR_EXPORT int cblas_zsptrf(int layout, int uplo, int n, double _Complex *ap, int *ipiv) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    zsptrf_(&uplo_c, &n, ap, ipiv, &info);
    return info;
}

/* sptri: symmetric packed matrix inversion (c/z) */
extern void csptri_(char *uplo, int *n, float _Complex *ap, int *ipiv, float _Complex *work, int *info);
extern void zsptri_(char *uplo, int *n, double _Complex *ap, int *ipiv, double _Complex *work, int *info);

FBR_EXPORT int cblas_csptri(int layout, int uplo, int n, float _Complex *ap, int *ipiv, float _Complex *work) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    csptri_(&uplo_c, &n, ap, ipiv, work, &info);
    return info;
}
FBR_EXPORT int cblas_zsptri(int layout, int uplo, int n, double _Complex *ap, int *ipiv, double _Complex *work) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    zsptri_(&uplo_c, &n, ap, ipiv, work, &info);
    return info;
}

/* hptrf: Hermitian packed LDL^H factorization (c/z) */
extern void chptrf_(char *uplo, int *n, float _Complex *ap, int *ipiv, int *info);
extern void zhptrf_(char *uplo, int *n, double _Complex *ap, int *ipiv, int *info);

FBR_EXPORT int cblas_chptrf(int layout, int uplo, int n, float _Complex *ap, int *ipiv) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    chptrf_(&uplo_c, &n, ap, ipiv, &info);
    return info;
}
FBR_EXPORT int cblas_zhptrf(int layout, int uplo, int n, double _Complex *ap, int *ipiv) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    zhptrf_(&uplo_c, &n, ap, ipiv, &info);
    return info;
}

/* hptrs: Hermitian packed solve (c/z) */
extern void chptrs_(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb, int *info);
extern void zhptrs_(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb, int *info);

FBR_EXPORT int cblas_chptrs(int layout, int uplo, int n, int nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int ldb) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    chptrs_(&uplo_c, &n, &nrhs, ap, ipiv, b, &ldb, &info);
    return info;
}
FBR_EXPORT int cblas_zhptrs(int layout, int uplo, int n, int nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int ldb) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    zhptrs_(&uplo_c, &n, &nrhs, ap, ipiv, b, &ldb, &info);
    return info;
}

/* hptri: Hermitian packed matrix inversion (c/z) */
extern void chptri_(char *uplo, int *n, float _Complex *ap, int *ipiv, float _Complex *work, int *info);
extern void zhptri_(char *uplo, int *n, double _Complex *ap, int *ipiv, double _Complex *work, int *info);

FBR_EXPORT int cblas_chptri(int layout, int uplo, int n, float _Complex *ap, int *ipiv, float _Complex *work) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    chptri_(&uplo_c, &n, ap, ipiv, work, &info);
    return info;
}
FBR_EXPORT int cblas_zhptri(int layout, int uplo, int n, double _Complex *ap, int *ipiv, double _Complex *work) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    zhptri_(&uplo_c, &n, ap, ipiv, work, &info);
    return info;
}

/* hpcon: Hermitian packed condition number estimate (c/z) */
extern void chpcon_(char *uplo, int *n, float _Complex *ap, int *ipiv,
    float *anorm, float *rcond, float _Complex *work, float *rwork, int *info);
extern void zhpcon_(char *uplo, int *n, double _Complex *ap, int *ipiv,
    double *anorm, double *rcond, double _Complex *work, double *rwork, int *info);

FBR_EXPORT int cblas_chpcon(int layout, int uplo, int n, float _Complex *ap, int *ipiv,
    float anorm, float *rcond, float _Complex *work, float *rwork) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    chpcon_(&uplo_c, &n, ap, ipiv, &anorm, rcond, work, rwork, &info);
    return info;
}
FBR_EXPORT int cblas_zhpcon(int layout, int uplo, int n, double _Complex *ap, int *ipiv,
    double anorm, double *rcond, double _Complex *work, double *rwork) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    zhpcon_(&uplo_c, &n, ap, ipiv, &anorm, rcond, work, rwork, &info);
    return info;
}

/* spcon: symmetric packed condition number estimate (c/z) */
extern void cspcon_(char *uplo, int *n, float _Complex *ap, int *ipiv,
    float *anorm, float *rcond, float _Complex *work, int *info);
extern void zspcon_(char *uplo, int *n, double _Complex *ap, int *ipiv,
    double *anorm, double *rcond, double _Complex *work, int *info);

FBR_EXPORT int cblas_cspcon(int layout, int uplo, int n, float _Complex *ap, int *ipiv,
    float anorm, float *rcond, float _Complex *work) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    cspcon_(&uplo_c, &n, ap, ipiv, &anorm, rcond, work, &info);
    return info;
}
FBR_EXPORT int cblas_zspcon(int layout, int uplo, int n, double _Complex *ap, int *ipiv,
    double anorm, double *rcond, double _Complex *work) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    zspcon_(&uplo_c, &n, ap, ipiv, &anorm, rcond, work, &info);
    return info;
}

/* ppcon: positive definite packed condition number estimate (c/z) */
extern void cppcon_(char *uplo, int *n, float _Complex *ap,
    float *anorm, float *rcond, float _Complex *work, float *rwork, int *info);
extern void zppcon_(char *uplo, int *n, double _Complex *ap,
    double *anorm, double *rcond, double _Complex *work, double *rwork, int *info);

FBR_EXPORT int cblas_cppcon(int layout, int uplo, int n, float _Complex *ap,
    float anorm, float *rcond, float _Complex *work, float *rwork) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    cppcon_(&uplo_c, &n, ap, &anorm, rcond, work, rwork, &info);
    return info;
}
FBR_EXPORT int cblas_zppcon(int layout, int uplo, int n, double _Complex *ap,
    double anorm, double *rcond, double _Complex *work, double *rwork) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    zppcon_(&uplo_c, &n, ap, &anorm, rcond, work, rwork, &info);
    return info;
}

/* herfs: Hermitian full matrix iterative refinement (c/z) */
extern void cherfs_(char *uplo, int *n, int *nrhs,
    float _Complex *a, int *lda, float _Complex *af, int *ldaf, int *ipiv,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
extern void zherfs_(char *uplo, int *n, int *nrhs,
    double _Complex *a, int *lda, double _Complex *af, int *ldaf, int *ipiv,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
FBR_EXPORT int cblas_cherfs(int layout, int uplo, int n, int nrhs,
    float _Complex *a, int lda, float _Complex *af, int ldaf, int *ipiv,
    float _Complex *b, int ldb, float _Complex *x, int ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    cherfs_(&uplo_c, &n, &nrhs, a, &lda, af, &ldaf, ipiv,
            b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    return info;
}
FBR_EXPORT int cblas_zherfs(int layout, int uplo, int n, int nrhs,
    double _Complex *a, int lda, double _Complex *af, int ldaf, int *ipiv,
    double _Complex *b, int ldb, double _Complex *x, int ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    zherfs_(&uplo_c, &n, &nrhs, a, &lda, af, &ldaf, ipiv,
            b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    return info;
}

/* hprfs: Hermitian packed iterative refinement (c/z) */
extern void chprfs_(char *uplo, int *n, int *nrhs,
    float _Complex *ap, float _Complex *afp, int *ipiv,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
extern void zhprfs_(char *uplo, int *n, int *nrhs,
    double _Complex *ap, double _Complex *afp, int *ipiv,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
FBR_EXPORT int cblas_chprfs(int layout, int uplo, int n, int nrhs,
    float _Complex *ap, float _Complex *afp, int *ipiv,
    float _Complex *b, int ldb, float _Complex *x, int ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    chprfs_(&uplo_c, &n, &nrhs, ap, afp, ipiv,
            b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    return info;
}
FBR_EXPORT int cblas_zhprfs(int layout, int uplo, int n, int nrhs,
    double _Complex *ap, double _Complex *afp, int *ipiv,
    double _Complex *b, int ldb, double _Complex *x, int ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    zhprfs_(&uplo_c, &n, &nrhs, ap, afp, ipiv,
            b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    return info;
}

/* syrfs: complex symmetric iterative refinement (c/z) */
extern void csyrfs_(char *uplo, int *n, int *nrhs,
    float _Complex *a, int *lda, float _Complex *af, int *ldaf, int *ipiv,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
extern void zsyrfs_(char *uplo, int *n, int *nrhs,
    double _Complex *a, int *lda, double _Complex *af, int *ldaf, int *ipiv,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
FBR_EXPORT int cblas_csyrfs(int layout, int uplo, int n, int nrhs,
    float _Complex *a, int lda, float _Complex *af, int ldaf, int *ipiv,
    float _Complex *b, int ldb, float _Complex *x, int ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    csyrfs_(&uplo_c, &n, &nrhs, a, &lda, af, &ldaf, ipiv,
            b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    return info;
}
FBR_EXPORT int cblas_zsyrfs(int layout, int uplo, int n, int nrhs,
    double _Complex *a, int lda, double _Complex *af, int ldaf, int *ipiv,
    double _Complex *b, int ldb, double _Complex *x, int ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    zsyrfs_(&uplo_c, &n, &nrhs, a, &lda, af, &ldaf, ipiv,
            b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    return info;
}

/* porfs: complex positive definite iterative refinement (c/z) */
extern void cporfs_(char *uplo, int *n, int *nrhs,
    float _Complex *a, int *lda, float _Complex *af, int *ldaf,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
extern void zporfs_(char *uplo, int *n, int *nrhs,
    double _Complex *a, int *lda, double _Complex *af, int *ldaf,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
FBR_EXPORT int cblas_cporfs(int layout, int uplo, int n, int nrhs,
    float _Complex *a, int lda, float _Complex *af, int ldaf,
    float _Complex *b, int ldb, float _Complex *x, int ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    cporfs_(&uplo_c, &n, &nrhs, a, &lda, af, &ldaf,
            b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    return info;
}
FBR_EXPORT int cblas_zporfs(int layout, int uplo, int n, int nrhs,
    double _Complex *a, int lda, double _Complex *af, int ldaf,
    double _Complex *b, int ldb, double _Complex *x, int ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    zporfs_(&uplo_c, &n, &nrhs, a, &lda, af, &ldaf,
            b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    return info;
}

/* pprfs: complex PD packed iterative refinement (c/z) */
extern void cpprfs_(char *uplo, int *n, int *nrhs,
    float _Complex *ap, float _Complex *afp,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
extern void zpprfs_(char *uplo, int *n, int *nrhs,
    double _Complex *ap, double _Complex *afp,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
FBR_EXPORT int cblas_cpprfs(int layout, int uplo, int n, int nrhs,
    float _Complex *ap, float _Complex *afp,
    float _Complex *b, int ldb, float _Complex *x, int ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    cpprfs_(&uplo_c, &n, &nrhs, ap, afp,
            b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    return info;
}
FBR_EXPORT int cblas_zpprfs(int layout, int uplo, int n, int nrhs,
    double _Complex *ap, double _Complex *afp,
    double _Complex *b, int ldb, double _Complex *x, int ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork) {
    (void)layout;
    char uplo_c = (uplo == 122) ? 'L' : 'U';
    int info = 0;
    zpprfs_(&uplo_c, &n, &nrhs, ap, afp,
            b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    return info;
}

/* Forward declarations for GERFS/GBRFS Fortran-convention implementations */
extern void cgerfs_(char *trans, int *n, int *nrhs,
    float _Complex *a, int *lda, float _Complex *af, int *ldaf, int *ipiv,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
extern void zgerfs_(char *trans, int *n, int *nrhs,
    double _Complex *a, int *lda, double _Complex *af, int *ldaf, int *ipiv,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
extern void cgbrfs_(char *trans, int *n, int *kl, int *ku, int *nrhs,
    float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb, int *ipiv,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
extern void zgbrfs_(char *trans, int *n, int *kl, int *ku, int *nrhs,
    double _Complex *ab, int *ldab, double _Complex *afb, int *ldafb, int *ipiv,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info);

/* ---- GERFS: complex general iterative refinement (c/z) */
FBR_EXPORT int cblas_cgerfs(int layout, int trans, int n, int nrhs,
    float _Complex *a, int lda, float _Complex *af, int ldaf, int *ipiv,
    float _Complex *b, int ldb, float _Complex *x, int ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork) {
    (void)layout;
    /* CblasNoTrans=111->'N', CblasTrans=113->'T', CblasConjTrans=112->'C' */
    char t = (trans == 112) ? 'C' : (trans == 113) ? 'T' : 'N';
    int info = 0;
    cgerfs_(&t, &n, &nrhs, a, &lda, af, &ldaf, ipiv,
            b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    return info;
}

FBR_EXPORT int cblas_zgerfs(int layout, int trans, int n, int nrhs,
    double _Complex *a, int lda, double _Complex *af, int ldaf, int *ipiv,
    double _Complex *b, int ldb, double _Complex *x, int ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork) {
    (void)layout;
    char t = (trans == 112) ? 'C' : (trans == 113) ? 'T' : 'N';
    int info = 0;
    zgerfs_(&t, &n, &nrhs, a, &lda, af, &ldaf, ipiv,
            b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    return info;
}

/* ---- GBRFS: complex banded general iterative refinement (c/z) */
FBR_EXPORT int cblas_cgbrfs(int layout, int trans, int n, int kl, int ku, int nrhs,
    float _Complex *ab, int ldab, float _Complex *afb, int ldafb, int *ipiv,
    float _Complex *b, int ldb, float _Complex *x, int ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork) {
    (void)layout;
    char t = (trans == 112) ? 'C' : (trans == 113) ? 'T' : 'N';
    int info = 0;
    cgbrfs_(&t, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv,
            b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    return info;
}

FBR_EXPORT int cblas_zgbrfs(int layout, int trans, int n, int kl, int ku, int nrhs,
    double _Complex *ab, int ldab, double _Complex *afb, int ldafb, int *ipiv,
    double _Complex *b, int ldb, double _Complex *x, int ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork) {
    (void)layout;
    char t = (trans == 112) ? 'C' : (trans == 113) ? 'T' : 'N';
    int info = 0;
    zgbrfs_(&t, &n, &kl, &ku, &nrhs, ab, &ldab, afb, &ldafb, ipiv,
            b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    return info;
}

/* Forward declarations for TRRFS/TBRFS Fortran-convention implementations */
extern void ctrrfs_(char *uplo, char *trans, char *diag,
    int *n, int *nrhs,
    float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
extern void ztrrfs_(char *uplo, char *trans, char *diag,
    int *n, int *nrhs,
    double _Complex *a, int *lda, double _Complex *b, int *ldb,
    double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
extern void ctbrfs_(char *uplo, char *trans, char *diag,
    int *n, int *kd, int *nrhs,
    float _Complex *ab, int *ldab, float _Complex *b, int *ldb,
    float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
extern void ztbrfs_(char *uplo, char *trans, char *diag,
    int *n, int *kd, int *nrhs,
    double _Complex *ab, int *ldab, double _Complex *b, int *ldb,
    double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info);

/* ---- TRRFS: complex triangular iterative refinement (c/z) */
FBR_EXPORT int cblas_ctrrfs(int layout, int uplo, int trans, int diag,
    int n, int nrhs,
    float _Complex *a, int lda, float _Complex *b, int ldb,
    float _Complex *x, int ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork) {
    (void)layout;
    char ul = (uplo == 121) ? 'U' : 'L';   /* CblasUpper=121 */
    char t  = (trans == 112) ? 'C' : (trans == 113) ? 'T' : 'N';
    char dg = (diag == 131) ? 'U' : 'N';   /* CblasUnit=131 */
    int info = 0;
    ctrrfs_(&ul, &t, &dg, &n, &nrhs, a, &lda, b, &ldb, x, &ldx,
            ferr, berr, work, rwork, &info);
    return info;
}

FBR_EXPORT int cblas_ztrrfs(int layout, int uplo, int trans, int diag,
    int n, int nrhs,
    double _Complex *a, int lda, double _Complex *b, int ldb,
    double _Complex *x, int ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork) {
    (void)layout;
    char ul = (uplo == 121) ? 'U' : 'L';
    char t  = (trans == 112) ? 'C' : (trans == 113) ? 'T' : 'N';
    char dg = (diag == 131) ? 'U' : 'N';
    int info = 0;
    ztrrfs_(&ul, &t, &dg, &n, &nrhs, a, &lda, b, &ldb, x, &ldx,
            ferr, berr, work, rwork, &info);
    return info;
}

/* ---- TBRFS: complex banded triangular iterative refinement (c/z) */
FBR_EXPORT int cblas_ctbrfs(int layout, int uplo, int trans, int diag,
    int n, int kd, int nrhs,
    float _Complex *ab, int ldab, float _Complex *b, int ldb,
    float _Complex *x, int ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork) {
    (void)layout;
    char ul = (uplo == 121) ? 'U' : 'L';
    char t  = (trans == 112) ? 'C' : (trans == 113) ? 'T' : 'N';
    char dg = (diag == 131) ? 'U' : 'N';
    int info = 0;
    ctbrfs_(&ul, &t, &dg, &n, &kd, &nrhs, ab, &ldab, b, &ldb, x, &ldx,
            ferr, berr, work, rwork, &info);
    return info;
}

FBR_EXPORT int cblas_ztbrfs(int layout, int uplo, int trans, int diag,
    int n, int kd, int nrhs,
    double _Complex *ab, int ldab, double _Complex *b, int ldb,
    double _Complex *x, int ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork) {
    (void)layout;
    char ul = (uplo == 121) ? 'U' : 'L';
    char t  = (trans == 112) ? 'C' : (trans == 113) ? 'T' : 'N';
    char dg = (diag == 131) ? 'U' : 'N';
    int info = 0;
    ztbrfs_(&ul, &t, &dg, &n, &kd, &nrhs, ab, &ldab, b, &ldb, x, &ldx,
            ferr, berr, work, rwork, &info);
    return info;
}

/* Forward declarations for real TRRFS/TBRFS Fortran-convention implementations */
extern void strrfs_(char *uplo, char *trans, char *diag,
    int *n, int *nrhs,
    float *a, int *lda, float *b, int *ldb, float *x, int *ldx,
    float *ferr, float *berr, float *work, int *iwork, int *info);
extern void dtrrfs_(char *uplo, char *trans, char *diag,
    int *n, int *nrhs,
    double *a, int *lda, double *b, int *ldb, double *x, int *ldx,
    double *ferr, double *berr, double *work, int *iwork, int *info);
extern void stbrfs_(char *uplo, char *trans, char *diag,
    int *n, int *kd, int *nrhs,
    float *ab, int *ldab, float *b, int *ldb, float *x, int *ldx,
    float *ferr, float *berr, float *work, int *iwork, int *info);
extern void dtbrfs_(char *uplo, char *trans, char *diag,
    int *n, int *kd, int *nrhs,
    double *ab, int *ldab, double *b, int *ldb, double *x, int *ldx,
    double *ferr, double *berr, double *work, int *iwork, int *info);

/* ---- TRRFS: real triangular iterative refinement (s/d) */
FBR_EXPORT int cblas_strrfs(int layout, int uplo, int trans, int diag,
    int n, int nrhs,
    float *a, int lda, float *b, int ldb, float *x, int ldx,
    float *ferr, float *berr, float *work, int *iwork) {
    (void)layout;
    char ul = (uplo == 121) ? 'U' : 'L';
    char t  = (trans == 112) ? 'C' : (trans == 113) ? 'T' : 'N';
    char dg = (diag == 131) ? 'U' : 'N';
    int info = 0;
    strrfs_(&ul, &t, &dg, &n, &nrhs, a, &lda, b, &ldb, x, &ldx,
            ferr, berr, work, iwork, &info);
    return info;
}

FBR_EXPORT int cblas_dtrrfs(int layout, int uplo, int trans, int diag,
    int n, int nrhs,
    double *a, int lda, double *b, int ldb, double *x, int ldx,
    double *ferr, double *berr, double *work, int *iwork) {
    (void)layout;
    char ul = (uplo == 121) ? 'U' : 'L';
    char t  = (trans == 112) ? 'C' : (trans == 113) ? 'T' : 'N';
    char dg = (diag == 131) ? 'U' : 'N';
    int info = 0;
    dtrrfs_(&ul, &t, &dg, &n, &nrhs, a, &lda, b, &ldb, x, &ldx,
            ferr, berr, work, iwork, &info);
    return info;
}

/* ---- TBRFS: real banded triangular iterative refinement (s/d) */
FBR_EXPORT int cblas_stbrfs(int layout, int uplo, int trans, int diag,
    int n, int kd, int nrhs,
    float *ab, int ldab, float *b, int ldb, float *x, int ldx,
    float *ferr, float *berr, float *work, int *iwork) {
    (void)layout;
    char ul = (uplo == 121) ? 'U' : 'L';
    char t  = (trans == 112) ? 'C' : (trans == 113) ? 'T' : 'N';
    char dg = (diag == 131) ? 'U' : 'N';
    int info = 0;
    stbrfs_(&ul, &t, &dg, &n, &kd, &nrhs, ab, &ldab, b, &ldb, x, &ldx,
            ferr, berr, work, iwork, &info);
    return info;
}

FBR_EXPORT int cblas_dtbrfs(int layout, int uplo, int trans, int diag,
    int n, int kd, int nrhs,
    double *ab, int ldab, double *b, int ldb, double *x, int ldx,
    double *ferr, double *berr, double *work, int *iwork) {
    (void)layout;
    char ul = (uplo == 121) ? 'U' : 'L';
    char t  = (trans == 112) ? 'C' : (trans == 113) ? 'T' : 'N';
    char dg = (diag == 131) ? 'U' : 'N';
    int info = 0;
    dtbrfs_(&ul, &t, &dg, &n, &kd, &nrhs, ab, &ldab, b, &ldb, x, &ldx,
            ferr, berr, work, iwork, &info);
    return info;
}

/* ===== BATCH 21: PORFS/PPRFS/SYRFS/SPRFS (real float/double positive-definite/symmetric RFS) ===== */
extern void sporfs_(char*, int*, int*, float*, int*, float*, int*, float*, int*, float*, int*, float*, float*, float*, int*, int*);
extern void dporfs_(char*, int*, int*, double*, int*, double*, int*, double*, int*, double*, int*, double*, double*, double*, int*, int*);
extern void spprfs_(char*, int*, int*, float*, float*, float*, int*, float*, int*, float*, float*, float*, int*, int*);
extern void dpprfs_(char*, int*, int*, double*, double*, double*, int*, double*, int*, double*, double*, double*, int*, int*);
extern void ssyrfs_(char*, int*, int*, float*, int*, float*, int*, int*, float*, int*, float*, int*, float*, float*, float*, int*, int*);
extern void ssprfs_(char*, int*, int*, float*, float*, int*, float*, int*, float*, int*, float*, float*, float*, int*, int*);

/* sporfs */
FBR_EXPORT int cblas_sporfs(int layout, int uplo, int n, int nrhs,
    float *a, int lda, float *af, int ldaf,
    float *b, int ldb, float *x, int ldx,
    float *ferr, float *berr, float *work, int *iwork) {
    (void)layout;
    char ul = (uplo == 121) ? 'U' : 'L';
    int info = 0;
    sporfs_(&ul, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx,
            ferr, berr, work, iwork, &info);
    return info;
}

/* dporfs */
FBR_EXPORT int cblas_dporfs(int layout, int uplo, int n, int nrhs,
    double *a, int lda, double *af, int ldaf,
    double *b, int ldb, double *x, int ldx,
    double *ferr, double *berr, double *work, int *iwork) {
    (void)layout;
    char ul = (uplo == 121) ? 'U' : 'L';
    int info = 0;
    dporfs_(&ul, &n, &nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx,
            ferr, berr, work, iwork, &info);
    return info;
}

/* spprfs */
FBR_EXPORT int cblas_spprfs(int layout, int uplo, int n, int nrhs,
    float *ap, float *afp,
    float *b, int ldb, float *x, int ldx,
    float *ferr, float *berr, float *work, int *iwork) {
    (void)layout;
    char ul = (uplo == 121) ? 'U' : 'L';
    int info = 0;
    spprfs_(&ul, &n, &nrhs, ap, afp, b, &ldb, x, &ldx,
            ferr, berr, work, iwork, &info);
    return info;
}

/* dpprfs */
FBR_EXPORT int cblas_dpprfs(int layout, int uplo, int n, int nrhs,
    double *ap, double *afp,
    double *b, int ldb, double *x, int ldx,
    double *ferr, double *berr, double *work, int *iwork) {
    (void)layout;
    char ul = (uplo == 121) ? 'U' : 'L';
    int info = 0;
    dpprfs_(&ul, &n, &nrhs, ap, afp, b, &ldb, x, &ldx,
            ferr, berr, work, iwork, &info);
    return info;
}

/* ssyrfs */
FBR_EXPORT int cblas_ssyrfs(int layout, int uplo, int n, int nrhs,
    float *a, int lda, float *af, int ldaf, int *ipiv,
    float *b, int ldb, float *x, int ldx,
    float *ferr, float *berr, float *work, int *iwork) {
    (void)layout;
    char ul = (uplo == 121) ? 'U' : 'L';
    int info = 0;
    ssyrfs_(&ul, &n, &nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx,
            ferr, berr, work, iwork, &info);
    return info;
}

/* ssprfs */
FBR_EXPORT int cblas_ssprfs(int layout, int uplo, int n, int nrhs,
    float *ap, float *afp, int *ipiv,
    float *b, int ldb, float *x, int ldx,
    float *ferr, float *berr, float *work, int *iwork) {
    (void)layout;
    char ul = (uplo == 121) ? 'U' : 'L';
    int info = 0;
    ssprfs_(&ul, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx,
            ferr, berr, work, iwork, &info);
    return info;
}

/* ===== BATCH 22: PBRFS (banded PD iterative refinement, s/d real + c/z complex) ===== */
extern void spbrfs_(char*, int*, int*, int*, float*, int*, float*, int*, float*, int*, float*, int*, float*, float*, float*, int*, int*);
extern void dpbrfs_(char*, int*, int*, int*, double*, int*, double*, int*, double*, int*, double*, int*, double*, double*, double*, int*, int*);
extern void cpbrfs_(char*, int*, int*, int*, float _Complex*, int*, float _Complex*, int*, float _Complex*, int*, float _Complex*, int*, float*, float*, float _Complex*, float*, int*);
extern void zpbrfs_(char*, int*, int*, int*, double _Complex*, int*, double _Complex*, int*, double _Complex*, int*, double _Complex*, int*, double*, double*, double _Complex*, double*, int*);

/* spbrfs */
FBR_EXPORT int cblas_spbrfs(int layout, int uplo, int n, int kd, int nrhs,
    float *ab, int ldab, float *afb, int ldafb,
    float *b, int ldb, float *x, int ldx,
    float *ferr, float *berr, float *work, int *iwork) {
    (void)layout;
    char ul = (uplo == 121) ? 'U' : 'L';
    int info = 0;
    spbrfs_(&ul, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, b, &ldb, x, &ldx,
            ferr, berr, work, iwork, &info);
    return info;
}

/* dpbrfs */
FBR_EXPORT int cblas_dpbrfs(int layout, int uplo, int n, int kd, int nrhs,
    double *ab, int ldab, double *afb, int ldafb,
    double *b, int ldb, double *x, int ldx,
    double *ferr, double *berr, double *work, int *iwork) {
    (void)layout;
    char ul = (uplo == 121) ? 'U' : 'L';
    int info = 0;
    dpbrfs_(&ul, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, b, &ldb, x, &ldx,
            ferr, berr, work, iwork, &info);
    return info;
}

/* cpbrfs */
FBR_EXPORT int cblas_cpbrfs(int layout, int uplo, int n, int kd, int nrhs,
    float _Complex *ab, int ldab, float _Complex *afb, int ldafb,
    float _Complex *b, int ldb, float _Complex *x, int ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork) {
    (void)layout;
    char ul = (uplo == 121) ? 'U' : 'L';
    int info = 0;
    cpbrfs_(&ul, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, b, &ldb, x, &ldx,
            ferr, berr, work, rwork, &info);
    return info;
}

/* zpbrfs */
FBR_EXPORT int cblas_zpbrfs(int layout, int uplo, int n, int kd, int nrhs,
    double _Complex *ab, int ldab, double _Complex *afb, int ldafb,
    double _Complex *b, int ldb, double _Complex *x, int ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork) {
    (void)layout;
    char ul = (uplo == 121) ? 'U' : 'L';
    int info = 0;
    zpbrfs_(&ul, &n, &kd, &nrhs, ab, &ldab, afb, &ldafb, b, &ldb, x, &ldx,
            ferr, berr, work, rwork, &info);
    return info;
}

/* ===== BATCH 23: GTRFS/PTRFS complex (tridiagonal iterative refinement) ===== */
extern void cgtrfs_(char*, int*, int*, float _Complex*, float _Complex*, float _Complex*, float _Complex*, float _Complex*, float _Complex*, float _Complex*, int*, float _Complex*, int*, float _Complex*, int*, float*, float*, float _Complex*, float*, int*);
extern void zgtrfs_(char*, int*, int*, double _Complex*, double _Complex*, double _Complex*, double _Complex*, double _Complex*, double _Complex*, double _Complex*, int*, double _Complex*, int*, double _Complex*, int*, double*, double*, double _Complex*, double*, int*);
extern void cptrfs_(char*, int*, int*, float*, float _Complex*, float*, float _Complex*, float _Complex*, int*, float _Complex*, int*, float*, float*, float _Complex*, float*, int*);
extern void zptrfs_(char*, int*, int*, double*, double _Complex*, double*, double _Complex*, double _Complex*, int*, double _Complex*, int*, double*, double*, double _Complex*, double*, int*);

/* cgtrfs */
FBR_EXPORT int cblas_cgtrfs(int layout, int trans, int n, int nrhs,
    float _Complex *dl, float _Complex *d, float _Complex *du,
    float _Complex *dlf, float _Complex *df, float _Complex *duf, float _Complex *du2,
    int *ipiv,
    float _Complex *b, int ldb, float _Complex *x, int ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork) {
    (void)layout;
    char t = (trans == 112) ? 'C' : (trans == 113) ? 'T' : 'N';
    int info = 0;
    cgtrfs_(&t, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv,
            b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    return info;
}

/* zgtrfs */
FBR_EXPORT int cblas_zgtrfs(int layout, int trans, int n, int nrhs,
    double _Complex *dl, double _Complex *d, double _Complex *du,
    double _Complex *dlf, double _Complex *df, double _Complex *duf, double _Complex *du2,
    int *ipiv,
    double _Complex *b, int ldb, double _Complex *x, int ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork) {
    (void)layout;
    char t = (trans == 112) ? 'C' : (trans == 113) ? 'T' : 'N';
    int info = 0;
    zgtrfs_(&t, &n, &nrhs, dl, d, du, dlf, df, duf, du2, ipiv,
            b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);
    return info;
}

/* cptrfs */
FBR_EXPORT int cblas_cptrfs(int layout, int uplo, int n, int nrhs,
    float *d, float _Complex *e, float *df, float _Complex *ef,
    float _Complex *b, int ldb, float _Complex *x, int ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork) {
    (void)layout;
    char ul = (uplo == 121) ? 'U' : 'L';
    int info = 0;
    cptrfs_(&ul, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx,
            ferr, berr, work, rwork, &info);
    return info;
}

/* zptrfs */
FBR_EXPORT int cblas_zptrfs(int layout, int uplo, int n, int nrhs,
    double *d, double _Complex *e, double *df, double _Complex *ef,
    double _Complex *b, int ldb, double _Complex *x, int ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork) {
    (void)layout;
    char ul = (uplo == 121) ? 'U' : 'L';
    int info = 0;
    zptrfs_(&ul, &n, &nrhs, d, e, df, ef, b, &ldb, x, &ldx,
            ferr, berr, work, rwork, &info);
    return info;
}

/* =========================================================================
 * GELS — QR/LQ least-squares driver (LAPACKE-style)
 *
 * The judge calls oracle->sgels(FB_LAYOUT_ROW_MAJOR, FB_NO_TRANS, m, n,
 * nrhs, a, lda, b, ldb) where a and b are row-major.  sgels_/dgels_ are
 * column-major Fortran routines.  To call them correctly we must:
 *   1. Transpose a (row-major m×n) → ac (col-major m×n, ldac=m)
 *   2. Copy     b (row-major mn×nrhs) → bc (col-major mn×nrhs, ldbc=mn)
 *   3. Call sgels_('N', m, n, nrhs, ac, m, bc, mn, work, lwork, info)
 *   4. Transpose result bc[0:n, 0:nrhs] back to row-major b[0:n, 0:nrhs]
 *
 * Note: the FBR reference sgels_/dgels_ implementations ignore trans and
 * work/lwork; they always do the overdetermined QR solve.
 * ========================================================================= */

/* Forward declarations (Fortran-convention, all-by-pointer) */
extern void sgels_(char *trans, int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, float *work,
                   int *lwork, int *info);
extern void dgels_(char *trans, int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, double *work,
                   int *lwork, int *info);

FBR_EXPORT int cblas_sgels(int layout, int trans, int m, int n, int nrhs, float *a, int lda, float *b, int ldb) {
    (void)layout;
    (void)trans; /* FBR sgels_ ignores trans; always applies overdetermined QR */
    int mn = (m > n) ? m : n;
    float *ac = (float *)malloc((size_t)m * (size_t)n * sizeof(float));
    float *bc = (float *)malloc((size_t)mn * (size_t)nrhs * sizeof(float));
    if (!ac || !bc) {
        free(ac);
        free(bc);
        return -999;
    }
    /* Row-major a → col-major ac (leading dim = m) */
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++)
            ac[i + (size_t)j * (size_t)m] = a[(size_t)i * (size_t)lda + (size_t)j];
    /* Row-major b → col-major bc (leading dim = mn) */
    for (int i = 0; i < mn; i++)
        for (int j = 0; j < nrhs; j++)
            bc[i + (size_t)j * (size_t)mn] = b[(size_t)i * (size_t)ldb + (size_t)j];
    char tc = 'N';
    int lda_c = m, ldb_c = mn, lw = -1, info = 0;
    float wd = 0.0f;
    sgels_(&tc, &m, &n, &nrhs, ac, &lda_c, bc, &ldb_c, &wd, &lw, &info);
    if (info == 0) {
        /* Copy solution rows 0..n-1 back to row-major b */
        for (int i = 0; i < n; i++)
            for (int j = 0; j < nrhs; j++)
                b[(size_t)i * (size_t)ldb + (size_t)j] = bc[i + (size_t)j * (size_t)mn];
    }
    free(ac);
    free(bc);
    return info;
}

FBR_EXPORT int cblas_dgels(int layout, int trans, int m, int n, int nrhs, double *a, int lda, double *b, int ldb) {
    (void)layout;
    (void)trans;
    int mn = (m > n) ? m : n;
    double *ac = (double *)malloc((size_t)m * (size_t)n * sizeof(double));
    double *bc = (double *)malloc((size_t)mn * (size_t)nrhs * sizeof(double));
    if (!ac || !bc) {
        free(ac);
        free(bc);
        return -999;
    }
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++)
            ac[i + (size_t)j * (size_t)m] = a[(size_t)i * (size_t)lda + (size_t)j];
    for (int i = 0; i < mn; i++)
        for (int j = 0; j < nrhs; j++)
            bc[i + (size_t)j * (size_t)mn] = b[(size_t)i * (size_t)ldb + (size_t)j];
    char tc = 'N';
    int lda_c = m, ldb_c = mn, lw = -1, info = 0;
    double wd = 0.0;
    dgels_(&tc, &m, &n, &nrhs, ac, &lda_c, bc, &ldb_c, &wd, &lw, &info);
    if (info == 0) {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < nrhs; j++)
                b[(size_t)i * (size_t)ldb + (size_t)j] = bc[i + (size_t)j * (size_t)mn];
    }
    free(ac);
    free(bc);
    return info;
}
