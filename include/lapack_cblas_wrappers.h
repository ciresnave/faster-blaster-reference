/**
 * @file lapack_cblas_wrappers.h
 * @brief Public LAPACK API for faster-blaster-reference.
 *
 * These cblas_* wrappers are the exported public API for LAPACK operations,
 * exactly as cblas_* wrappers are the public API for BLAS operations.
 * The _ref implementations are internal; only cblas_* symbols are exported
 * from libfaster_blaster_reference.dll.
 *
 * Signature notes:
 *  - cblas_spotrs/dpotrs/cpotrs/zpotrs: nrhs is LAST (matches _ref convention)
 *  - cblas_ssyev/dsyev/cheev/zheev: take const char* jobz/uplo (not char)
 *  - cblas_sgesdd/dgesdd: take full work arrays (caller allocates)
 *  - cblas_ssygv/dsygv: take full work array (caller allocates)
 */

#ifndef LAPACK_CBLAS_WRAPPERS_H
#define LAPACK_CBLAS_WRAPPERS_H

#include "fbr_export.h"
#include "blas_complex.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * GETRF: LU factorization
 * ========================================================================= */
FBR_EXPORT int cblas_sgetrf(int m, int n, float *a, int lda, int *ipiv);
FBR_EXPORT int cblas_dgetrf(int m, int n, double *a, int lda, int *ipiv);
FBR_EXPORT int cblas_cgetrf(int m, int n, float_complex *a, int lda, int *ipiv);
FBR_EXPORT int cblas_zgetrf(int m, int n, double_complex *a, int lda, int *ipiv);

/* =========================================================================
 * GETRS: Solve after LU
 * ========================================================================= */
FBR_EXPORT int cblas_sgetrs(char trans, int n, int nrhs,
                            const float *a, int lda, const int *ipiv,
                            float *b, int ldb);
FBR_EXPORT int cblas_dgetrs(char trans, int n, int nrhs,
                            const double *a, int lda, const int *ipiv,
                            double *b, int ldb);
FBR_EXPORT int cblas_cgetrs(char trans, int n, int nrhs,
                            const float_complex *a, int lda, const int *ipiv,
                            float_complex *b, int ldb);
FBR_EXPORT int cblas_zgetrs(char trans, int n, int nrhs,
                            const double_complex *a, int lda, const int *ipiv,
                            double_complex *b, int ldb);

/* =========================================================================
 * POTRF: Cholesky factorization
 * ========================================================================= */
FBR_EXPORT int cblas_spotrf(char uplo, int n, float *a, int lda);
FBR_EXPORT int cblas_dpotrf(char uplo, int n, double *a, int lda);
FBR_EXPORT int cblas_cpotrf(char uplo, int n, float_complex *a, int lda);
FBR_EXPORT int cblas_zpotrf(char uplo, int n, double_complex *a, int lda);

/* =========================================================================
 * POTRS: Solve after Cholesky — NOTE: nrhs is LAST parameter
 * ========================================================================= */
FBR_EXPORT int cblas_spotrs(char uplo, int n,
                            const float *a, int lda, float *b, int ldb,
                            int nrhs);
FBR_EXPORT int cblas_dpotrs(char uplo, int n,
                            const double *a, int lda, double *b, int ldb,
                            int nrhs);
FBR_EXPORT int cblas_cpotrs(char uplo, int n,
                            const float_complex *a, int lda,
                            float_complex *b, int ldb, int nrhs);
FBR_EXPORT int cblas_zpotrs(char uplo, int n,
                            const double_complex *a, int lda,
                            double_complex *b, int ldb, int nrhs);

/* =========================================================================
 * GEQRF: QR factorization
 * ========================================================================= */
FBR_EXPORT int cblas_sgeqrf(int m, int n, float *a, int lda, float *tau);
FBR_EXPORT int cblas_dgeqrf(int m, int n, double *a, int lda, double *tau);
FBR_EXPORT int cblas_cgeqrf(int m, int n, float_complex *a, int lda,
                            float_complex *tau);
FBR_EXPORT int cblas_zgeqrf(int m, int n, double_complex *a, int lda,
                            double_complex *tau);

/* =========================================================================
 * ORGQR / UNGQR: Generate Q from QR factorization
 * ========================================================================= */
FBR_EXPORT int cblas_sorgqr(int m, int n, int k,
                            float *a, int lda, const float *tau);
FBR_EXPORT int cblas_dorgqr(int m, int n, int k,
                            double *a, int lda, const double *tau);
FBR_EXPORT int cblas_cungqr(int m, int n, int k,
                            float_complex *a, int lda, const float_complex *tau);
FBR_EXPORT int cblas_zungqr(int m, int n, int k,
                            double_complex *a, int lda,
                            const double_complex *tau);

/* =========================================================================
 * SYEV / HEEV: Symmetric/Hermitian eigenvalue decomposition
 * Note: jobz and uplo are passed as const char* (pointer to char)
 *       z/ldz: eigenvector output array (pass a/lda for in-place)
 * ========================================================================= */
FBR_EXPORT int cblas_ssyev(const char *jobz, const char *uplo, int n,
                           float *a, int lda, float *w, float *z, int ldz);
FBR_EXPORT int cblas_dsyev(const char *jobz, const char *uplo, int n,
                           double *a, int lda, double *w, double *z, int ldz);
FBR_EXPORT int cblas_cheev(const char *jobz, const char *uplo, int n,
                           float_complex *a, int lda, float *w,
                           float_complex *z, int ldz);
FBR_EXPORT int cblas_zheev(const char *jobz, const char *uplo, int n,
                           double_complex *a, int lda, double *w,
                           double_complex *z, int ldz);

/* =========================================================================
 * GESVD: Singular value decomposition (no superb output)
 * ========================================================================= */
FBR_EXPORT int cblas_sgesvd(const char *jobu, const char *jobvt,
                            int m, int n, float *a, int lda,
                            float *s, float *u, int ldu,
                            float *vt, int ldvt);
FBR_EXPORT int cblas_dgesvd(const char *jobu, const char *jobvt,
                            int m, int n, double *a, int lda,
                            double *s, double *u, int ldu,
                            double *vt, int ldvt);
FBR_EXPORT int cblas_cgesvd(const char *jobu, const char *jobvt,
                            int m, int n, float_complex *a, int lda,
                            float *s, float_complex *u, int ldu,
                            float_complex *vt, int ldvt);
FBR_EXPORT int cblas_zgesvd(const char *jobu, const char *jobvt,
                            int m, int n, double_complex *a, int lda,
                            double *s, double_complex *u, int ldu,
                            double_complex *vt, int ldvt);

/* =========================================================================
 * GEEV: General eigenvalue decomposition
 * Real: wr+wi outputs; Complex: single w output
 * ========================================================================= */
FBR_EXPORT int cblas_sgeev(const char *jobvl, const char *jobvr, int n,
                           float *a, int lda, float *wr, float *wi,
                           float *vl, int ldvl, float *vr, int ldvr);
FBR_EXPORT int cblas_dgeev(const char *jobvl, const char *jobvr, int n,
                           double *a, int lda, double *wr, double *wi,
                           double *vl, int ldvl, double *vr, int ldvr);
FBR_EXPORT int cblas_cgeev(const char *jobvl, const char *jobvr, int n,
                           float_complex *a, int lda, float_complex *w,
                           float_complex *vl, int ldvl,
                           float_complex *vr, int ldvr);
FBR_EXPORT int cblas_zgeev(const char *jobvl, const char *jobvr, int n,
                           double_complex *a, int lda, double_complex *w,
                           double_complex *vl, int ldvl,
                           double_complex *vr, int ldvr);

/* =========================================================================
 * GESDD: Divide-and-conquer SVD (caller provides work arrays)
 * ========================================================================= */
FBR_EXPORT int cblas_sgesdd(char jobz, int m, int n, float *a, int lda,
                            float *s, float *u, int ldu, float *vt, int ldvt,
                            float *work, int lwork, int *iwork, int *info);
FBR_EXPORT int cblas_dgesdd(char jobz, int m, int n, double *a, int lda,
                            double *s, double *u, int ldu, double *vt, int ldvt,
                            double *work, int lwork, int *iwork, int *info);

/* =========================================================================
 * SYGV / DSYGV: Generalized symmetric eigenvalue problem (caller provides work)
 * ========================================================================= */
FBR_EXPORT int cblas_ssygv(int itype, char jobz, char uplo, int n,
                           float *a, int lda, float *b, int ldb, float *w,
                           float *work, int lwork, int *info);
FBR_EXPORT int cblas_dsygv(int itype, char jobz, char uplo, int n,
                           double *a, int lda, double *b, int ldb, double *w,
                           double *work, int lwork, int *info);

#ifdef __cplusplus
}
#endif

#endif /* LAPACK_CBLAS_WRAPPERS_H */
