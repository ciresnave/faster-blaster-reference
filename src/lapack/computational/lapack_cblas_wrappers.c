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
#include "lapack_cblas_wrappers.h"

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

/* SYGV */
int ssygv_ref(int itype, char jobz, char uplo, int n, float *a, int lda,
              float *b, int ldb, float *w, float *work, int lwork, int *info);
int dsygv_ref(int itype, char jobz, char uplo, int n, double *a, int lda,
              double *b, int ldb, double *w, double *work, int lwork, int *info);

/* =========================================================================
 * GETRF wrappers
 * ========================================================================= */
FBR_EXPORT int cblas_sgetrf(int m, int n, float *a, int lda, int *ipiv) {
    return sgetrf_ref(m, n, a, lda, ipiv);
}
FBR_EXPORT int cblas_dgetrf(int m, int n, double *a, int lda, int *ipiv) {
    return dgetrf_ref(m, n, a, lda, ipiv);
}
FBR_EXPORT int cblas_cgetrf(int m, int n, float_complex *a, int lda, int *ipiv) {
    return cgetrf_ref(m, n, (float _Complex *)a, lda, ipiv);
}
FBR_EXPORT int cblas_zgetrf(int m, int n, double_complex *a, int lda, int *ipiv) {
    return zgetrf_ref(m, n, (double _Complex *)a, lda, ipiv);
}

/* =========================================================================
 * GETRS wrappers
 * ========================================================================= */
FBR_EXPORT int cblas_sgetrs(char trans, int n, int nrhs,
                            const float *a, int lda, const int *ipiv,
                            float *b, int ldb) {
    return sgetrs_ref(trans, n, nrhs, a, lda, ipiv, b, ldb);
}
FBR_EXPORT int cblas_dgetrs(char trans, int n, int nrhs,
                            const double *a, int lda, const int *ipiv,
                            double *b, int ldb) {
    return dgetrs_ref(trans, n, nrhs, a, lda, ipiv, b, ldb);
}
FBR_EXPORT int cblas_cgetrs(char trans, int n, int nrhs,
                            const float_complex *a, int lda, const int *ipiv,
                            float_complex *b, int ldb) {
    return cgetrs_ref(trans, n, nrhs,
                      (const float _Complex *)a, lda, ipiv,
                      (float _Complex *)b, ldb);
}
FBR_EXPORT int cblas_zgetrs(char trans, int n, int nrhs,
                            const double_complex *a, int lda, const int *ipiv,
                            double_complex *b, int ldb) {
    return zgetrs_ref(trans, n, nrhs,
                      (const double _Complex *)a, lda, ipiv,
                      (double _Complex *)b, ldb);
}

/* =========================================================================
 * POTRF wrappers
 * ========================================================================= */
FBR_EXPORT int cblas_spotrf(char uplo, int n, float *a, int lda) {
    return spotrf_ref(uplo, n, a, lda);
}
FBR_EXPORT int cblas_dpotrf(char uplo, int n, double *a, int lda) {
    return dpotrf_ref(uplo, n, a, lda);
}
FBR_EXPORT int cblas_cpotrf(char uplo, int n, float_complex *a, int lda) {
    return cpotrf_ref(uplo, n, (float _Complex *)a, lda);
}
FBR_EXPORT int cblas_zpotrf(char uplo, int n, double_complex *a, int lda) {
    return zpotrf_ref(uplo, n, (double _Complex *)a, lda);
}

/* =========================================================================
 * POTRS wrappers — nrhs is LAST (matches _ref convention)
 * ========================================================================= */
FBR_EXPORT int cblas_spotrs(char uplo, int n,
                            const float *a, int lda, float *b, int ldb,
                            int nrhs) {
    return spotrs_ref(uplo, n, a, lda, b, ldb, nrhs);
}
FBR_EXPORT int cblas_dpotrs(char uplo, int n,
                            const double *a, int lda, double *b, int ldb,
                            int nrhs) {
    return dpotrs_ref(uplo, n, a, lda, b, ldb, nrhs);
}
FBR_EXPORT int cblas_cpotrs(char uplo, int n,
                            const float_complex *a, int lda,
                            float_complex *b, int ldb, int nrhs) {
    return cpotrs_ref(uplo, n,
                      (const float _Complex *)a, lda,
                      (float _Complex *)b, ldb, nrhs);
}
FBR_EXPORT int cblas_zpotrs(char uplo, int n,
                            const double_complex *a, int lda,
                            double_complex *b, int ldb, int nrhs) {
    return zpotrs_ref(uplo, n,
                      (const double _Complex *)a, lda,
                      (double _Complex *)b, ldb, nrhs);
}

/* =========================================================================
 * GEQRF wrappers
 * ========================================================================= */
FBR_EXPORT int cblas_sgeqrf(int m, int n, float *a, int lda, float *tau) {
    return sgeqrf_ref(m, n, a, lda, tau);
}
FBR_EXPORT int cblas_dgeqrf(int m, int n, double *a, int lda, double *tau) {
    return dgeqrf_ref(m, n, a, lda, tau);
}
FBR_EXPORT int cblas_cgeqrf(int m, int n, float_complex *a, int lda,
                            float_complex *tau) {
    return cgeqrf_ref(m, n, (float _Complex *)a, lda, (float _Complex *)tau);
}
FBR_EXPORT int cblas_zgeqrf(int m, int n, double_complex *a, int lda,
                            double_complex *tau) {
    return zgeqrf_ref(m, n, (double _Complex *)a, lda, (double _Complex *)tau);
}

/* =========================================================================
 * ORGQR / UNGQR wrappers
 * ========================================================================= */
FBR_EXPORT int cblas_sorgqr(int m, int n, int k,
                            float *a, int lda, const float *tau) {
    return sorgqr_ref(m, n, k, a, lda, tau);
}
FBR_EXPORT int cblas_dorgqr(int m, int n, int k,
                            double *a, int lda, const double *tau) {
    return dorgqr_ref(m, n, k, a, lda, tau);
}
FBR_EXPORT int cblas_cungqr(int m, int n, int k,
                            float_complex *a, int lda,
                            const float_complex *tau) {
    return cungqr_ref(m, n, k,
                      (float _Complex *)a, lda,
                      (const float _Complex *)tau);
}
FBR_EXPORT int cblas_zungqr(int m, int n, int k,
                            double_complex *a, int lda,
                            const double_complex *tau) {
    return zungqr_ref(m, n, k,
                      (double _Complex *)a, lda,
                      (const double _Complex *)tau);
}

/* =========================================================================
 * SYEV / HEEV wrappers
 * ========================================================================= */
FBR_EXPORT int cblas_ssyev(const char *jobz, const char *uplo, int n,
                           float *a, int lda, float *w, float *z, int ldz) {
    return ssyev_ref(jobz, uplo, n, a, lda, w, z, ldz);
}
FBR_EXPORT int cblas_dsyev(const char *jobz, const char *uplo, int n,
                           double *a, int lda, double *w, double *z, int ldz) {
    return dsyev_ref(jobz, uplo, n, a, lda, w, z, ldz);
}
FBR_EXPORT int cblas_cheev(const char *jobz, const char *uplo, int n,
                           float_complex *a, int lda, float *w,
                           float_complex *z, int ldz) {
    return cheev_ref(jobz, uplo, n, (float _Complex *)a, lda, w,
                     (float _Complex *)z, ldz);
}
FBR_EXPORT int cblas_zheev(const char *jobz, const char *uplo, int n,
                           double_complex *a, int lda, double *w,
                           double_complex *z, int ldz) {
    return zheev_ref(jobz, uplo, n, (double _Complex *)a, lda, w,
                     (double _Complex *)z, ldz);
}

/* =========================================================================
 * GESVD wrappers (no superb output)
 * ========================================================================= */
FBR_EXPORT int cblas_sgesvd(const char *jobu, const char *jobvt,
                            int m, int n, float *a, int lda,
                            float *s, float *u, int ldu,
                            float *vt, int ldvt) {
    return sgesvd_ref(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt);
}
FBR_EXPORT int cblas_dgesvd(const char *jobu, const char *jobvt,
                            int m, int n, double *a, int lda,
                            double *s, double *u, int ldu,
                            double *vt, int ldvt) {
    return dgesvd_ref(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt);
}
FBR_EXPORT int cblas_cgesvd(const char *jobu, const char *jobvt,
                            int m, int n, float_complex *a, int lda,
                            float *s, float_complex *u, int ldu,
                            float_complex *vt, int ldvt) {
    return cgesvd_ref(jobu, jobvt, m, n,
                      (float _Complex *)a, lda, s,
                      (float _Complex *)u, ldu,
                      (float _Complex *)vt, ldvt);
}
FBR_EXPORT int cblas_zgesvd(const char *jobu, const char *jobvt,
                            int m, int n, double_complex *a, int lda,
                            double *s, double_complex *u, int ldu,
                            double_complex *vt, int ldvt) {
    return zgesvd_ref(jobu, jobvt, m, n,
                      (double _Complex *)a, lda, s,
                      (double _Complex *)u, ldu,
                      (double _Complex *)vt, ldvt);
}

/* =========================================================================
 * GEEV wrappers
 * ========================================================================= */
FBR_EXPORT int cblas_sgeev(const char *jobvl, const char *jobvr, int n,
                           float *a, int lda, float *wr, float *wi,
                           float *vl, int ldvl, float *vr, int ldvr) {
    return sgeev_ref(jobvl, jobvr, n, a, lda, wr, wi, vl, ldvl, vr, ldvr);
}
FBR_EXPORT int cblas_dgeev(const char *jobvl, const char *jobvr, int n,
                           double *a, int lda, double *wr, double *wi,
                           double *vl, int ldvl, double *vr, int ldvr) {
    return dgeev_ref(jobvl, jobvr, n, a, lda, wr, wi, vl, ldvl, vr, ldvr);
}
FBR_EXPORT int cblas_cgeev(const char *jobvl, const char *jobvr, int n,
                           float_complex *a, int lda, float_complex *w,
                           float_complex *vl, int ldvl,
                           float_complex *vr, int ldvr) {
    return cgeev_ref(jobvl, jobvr, n,
                     (float _Complex *)a, lda,
                     (float _Complex *)w,
                     (float _Complex *)vl, ldvl,
                     (float _Complex *)vr, ldvr);
}
FBR_EXPORT int cblas_zgeev(const char *jobvl, const char *jobvr, int n,
                           double_complex *a, int lda, double_complex *w,
                           double_complex *vl, int ldvl,
                           double_complex *vr, int ldvr) {
    return zgeev_ref(jobvl, jobvr, n,
                     (double _Complex *)a, lda,
                     (double _Complex *)w,
                     (double _Complex *)vl, ldvl,
                     (double _Complex *)vr, ldvr);
}

/* =========================================================================
 * GESDD wrappers (caller provides work/iwork arrays)
 * ========================================================================= */
FBR_EXPORT int cblas_sgesdd(char jobz, int m, int n, float *a, int lda,
                            float *s, float *u, int ldu, float *vt, int ldvt,
                            float *work, int lwork, int *iwork, int *info) {
    sgesdd_ref(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, iwork, info);
    return *info;
}
FBR_EXPORT int cblas_dgesdd(char jobz, int m, int n, double *a, int lda,
                            double *s, double *u, int ldu, double *vt, int ldvt,
                            double *work, int lwork, int *iwork, int *info) {
    dgesdd_ref(jobz, m, n, a, lda, s, u, ldu, vt, ldvt, work, lwork, iwork, info);
    return *info;
}

/* =========================================================================
 * SYGV / DSYGV wrappers (caller provides work array)
 * ========================================================================= */
FBR_EXPORT int cblas_ssygv(int itype, char jobz, char uplo, int n,
                           float *a, int lda, float *b, int ldb, float *w,
                           float *work, int lwork, int *info) {
    ssygv_ref(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, info);
    return *info;
}
FBR_EXPORT int cblas_dsygv(int itype, char jobz, char uplo, int n,
                           double *a, int lda, double *b, int ldb, double *w,
                           double *work, int lwork, int *info) {
    dsygv_ref(itype, jobz, uplo, n, a, lda, b, ldb, w, work, lwork, info);
    return *info;
}
