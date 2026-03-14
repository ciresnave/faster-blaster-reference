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
 *  - All functions take int layout as first param (ignored, col-major assumed)
 *  - cblas_sgetrs/dgetrs/cgetrs/zgetrs: trans is int (111=NoTrans,112=Trans,113=ConjTrans)
 *  - cblas_spotrf/.../potrs/...: uplo is int (121=Upper, 122=Lower)
 *  - cblas_spotrs/dpotrs/cpotrs/zpotrs: nrhs is 4th param (after layout,uplo,n)
 *  - cblas_ssyev/dsyev/cheev/zheev: jobz char by value, uplo int
 *  - cblas_sgesdd/dgesdd: work allocated internally
 *  - cblas_ssygv/dsygv: work allocated internally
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
 * Vtable ABI: (int layout, int m, int n, T *A, int lda, int *ipiv)
 * ========================================================================= */
FBR_EXPORT int cblas_sgetrf(int layout, int m, int n, float *a, int lda, int *ipiv);
FBR_EXPORT int cblas_dgetrf(int layout, int m, int n, double *a, int lda, int *ipiv);
FBR_EXPORT int cblas_cgetrf(int layout, int m, int n, float_complex *a, int lda, int *ipiv);
FBR_EXPORT int cblas_zgetrf(int layout, int m, int n, double_complex *a, int lda, int *ipiv);

/* =========================================================================
 * GETRS: Solve after LU
 * trans: int (111=NoTrans, 112=Trans, 113=ConjTrans)
 * ========================================================================= */
FBR_EXPORT int cblas_sgetrs(int layout, int trans, int n, int nrhs,
                            const float *a, int lda, const int *ipiv,
                            float *b, int ldb);
FBR_EXPORT int cblas_dgetrs(int layout, int trans, int n, int nrhs,
                            const double *a, int lda, const int *ipiv,
                            double *b, int ldb);
FBR_EXPORT int cblas_cgetrs(int layout, int trans, int n, int nrhs,
                            const float_complex *a, int lda, const int *ipiv,
                            float_complex *b, int ldb);
FBR_EXPORT int cblas_zgetrs(int layout, int trans, int n, int nrhs,
                            const double_complex *a, int lda, const int *ipiv,
                            double_complex *b, int ldb);

/* =========================================================================
 * POTRF: Cholesky factorization
 * uplo: int (121=Upper, 122=Lower)
 * ========================================================================= */
FBR_EXPORT int cblas_spotrf(int layout, int uplo, int n, float *a, int lda);
FBR_EXPORT int cblas_dpotrf(int layout, int uplo, int n, double *a, int lda);
FBR_EXPORT int cblas_cpotrf(int layout, int uplo, int n, float_complex *a, int lda);
FBR_EXPORT int cblas_zpotrf(int layout, int uplo, int n, double_complex *a, int lda);

/* =========================================================================
 * POTRS: Solve after Cholesky
 * uplo: int (121=Upper, 122=Lower); nrhs is 4th param (vtable order)
 * ========================================================================= */
FBR_EXPORT int cblas_spotrs(int layout, int uplo, int n, int nrhs,
                            const float *a, int lda, float *b, int ldb);
FBR_EXPORT int cblas_dpotrs(int layout, int uplo, int n, int nrhs,
                            const double *a, int lda, double *b, int ldb);
FBR_EXPORT int cblas_cpotrs(int layout, int uplo, int n, int nrhs,
                            const float_complex *a, int lda,
                            float_complex *b, int ldb);
FBR_EXPORT int cblas_zpotrs(int layout, int uplo, int n, int nrhs,
                            const double_complex *a, int lda,
                            double_complex *b, int ldb);

/* =========================================================================
 * GEQRF: QR factorization
 * ========================================================================= */
FBR_EXPORT int cblas_sgeqrf(int layout, int m, int n, float *a, int lda, float *tau);
FBR_EXPORT int cblas_dgeqrf(int layout, int m, int n, double *a, int lda, double *tau);
FBR_EXPORT int cblas_cgeqrf(int layout, int m, int n, float_complex *a, int lda,
                            float_complex *tau);
FBR_EXPORT int cblas_zgeqrf(int layout, int m, int n, double_complex *a, int lda,
                            double_complex *tau);

/* =========================================================================
 * ORGQR / UNGQR: Generate Q from QR factorization
 * ========================================================================= */
FBR_EXPORT int cblas_sorgqr(int layout, int m, int n, int k,
                            float *a, int lda, const float *tau);
FBR_EXPORT int cblas_dorgqr(int layout, int m, int n, int k,
                            double *a, int lda, const double *tau);
FBR_EXPORT int cblas_cungqr(int layout, int m, int n, int k,
                            float_complex *a, int lda, const float_complex *tau);
FBR_EXPORT int cblas_zungqr(int layout, int m, int n, int k,
                            double_complex *a, int lda,
                            const double_complex *tau);

/* =========================================================================
 * SYEV / HEEV: Symmetric/Hermitian eigenvalue decomposition
 * Standard CBLAS ABI: layout (int), jobz (char), uplo (int enum),
 *                     n, A, lda, W (eigenvalues).
 * Eigenvectors (when jobz='V') overwrite A on exit.
 * ========================================================================= */
FBR_EXPORT int cblas_ssyev(int layout, char jobz, int uplo, int n,
                           float *a, int lda, float *w);
FBR_EXPORT int cblas_dsyev(int layout, char jobz, int uplo, int n,
                           double *a, int lda, double *w);
FBR_EXPORT int cblas_cheev(int layout, char jobz, int uplo, int n,
                           float_complex *a, int lda, float *w);
FBR_EXPORT int cblas_zheev(int layout, char jobz, int uplo, int n,
                           double_complex *a, int lda, double *w);

/* =========================================================================
 * GESVD: Singular value decomposition
 * Standard CBLAS ABI: layout, jobu/jobvt (char by value), superb (superdiag).
 * ========================================================================= */
FBR_EXPORT int cblas_sgesvd(int layout, char jobu, char jobvt,
                            int m, int n, float *a, int lda,
                            float *s, float *u, int ldu,
                            float *vt, int ldvt, float *superb);
FBR_EXPORT int cblas_dgesvd(int layout, char jobu, char jobvt,
                            int m, int n, double *a, int lda,
                            double *s, double *u, int ldu,
                            double *vt, int ldvt, double *superb);
FBR_EXPORT int cblas_cgesvd(int layout, char jobu, char jobvt,
                            int m, int n, float_complex *a, int lda,
                            float *s, float_complex *u, int ldu,
                            float_complex *vt, int ldvt, float *superb);
FBR_EXPORT int cblas_zgesvd(int layout, char jobu, char jobvt,
                            int m, int n, double_complex *a, int lda,
                            double *s, double_complex *u, int ldu,
                            double_complex *vt, int ldvt, double *superb);

/* =========================================================================
 * GEEV: General eigenvalue decomposition
 * Standard CBLAS ABI: layout, jobvl/jobvr (char by value).
 * Real variants: separate wr/wi outputs.
 * Complex variants: single w output.
 * ========================================================================= */
FBR_EXPORT int cblas_sgeev(int layout, char jobvl, char jobvr, int n,
                           float *a, int lda, float *wr, float *wi,
                           float *vl, int ldvl, float *vr, int ldvr);
FBR_EXPORT int cblas_dgeev(int layout, char jobvl, char jobvr, int n,
                           double *a, int lda, double *wr, double *wi,
                           double *vl, int ldvl, double *vr, int ldvr);
FBR_EXPORT int cblas_cgeev(int layout, char jobvl, char jobvr, int n,
                           float_complex *a, int lda, float_complex *w,
                           float_complex *vl, int ldvl,
                           float_complex *vr, int ldvr);
FBR_EXPORT int cblas_zgeev(int layout, char jobvl, char jobvr, int n,
                           double_complex *a, int lda, double_complex *w,
                           double_complex *vl, int ldvl,
                           double_complex *vr, int ldvr);

/* =========================================================================
 * GESDD: Divide-and-conquer SVD (work allocated internally)
 * ========================================================================= */
FBR_EXPORT int cblas_sgesdd(int layout, char jobz, int m, int n, float *a, int lda,
                            float *s, float *u, int ldu, float *vt, int ldvt);
FBR_EXPORT int cblas_dgesdd(int layout, char jobz, int m, int n, double *a, int lda,
                            double *s, double *u, int ldu, double *vt, int ldvt);
FBR_EXPORT int cblas_cgesdd(int layout, char jobz, int m, int n, float_complex *a, int lda,
                            float *s, float_complex *u, int ldu, float_complex *vt, int ldvt);
FBR_EXPORT int cblas_zgesdd(int layout, char jobz, int m, int n, double_complex *a, int lda,
                            double *s, double_complex *u, int ldu, double_complex *vt, int ldvt);

/* =========================================================================
 * SYGV / DSYGV: Generalized symmetric eigenvalue problem (work allocated internally)
 * Standard CBLAS ABI: layout, itype, jobz, uplo (int enum), n, A, lda, B, ldb, W.
 * ========================================================================= */
FBR_EXPORT int cblas_ssygv(int layout, int itype, char jobz, int uplo, int n,
                           float *a, int lda, float *b, int ldb, float *w);
FBR_EXPORT int cblas_dsygv(int layout, int itype, char jobz, int uplo, int n,
                           double *a, int lda, double *b, int ldb, double *w);

/* =========================================================================
 * HEGV / ZHEGV: Generalized Hermitian eigenvalue problem (work allocated internally)
 * ========================================================================= */
FBR_EXPORT int cblas_chegv(int layout, int itype, char jobz, int uplo, int n,
                           float_complex *a, int lda, float_complex *b, int ldb, float *w);
FBR_EXPORT int cblas_zhegv(int layout, int itype, char jobz, int uplo, int n,
                           double_complex *a, int lda, double_complex *b, int ldb, double *w);

/* =========================================================================
 * GTTRF / GTTRS: LU factorization and solve for general tridiagonal matrix.
 * ========================================================================= */
FBR_EXPORT int cblas_sgttrf(int layout, int n, float *dl, float *d, float *du, float *du2, int *ipiv, int *info);
FBR_EXPORT int cblas_dgttrf(int layout, int n, double *dl, double *d, double *du, double *du2, int *ipiv, int *info);
FBR_EXPORT int cblas_cgttrf(int layout, int n, float_complex *dl, float_complex *d, float_complex *du, float_complex *du2, int *ipiv, int *info);
FBR_EXPORT int cblas_zgttrf(int layout, int n, double_complex *dl, double_complex *d, double_complex *du, double_complex *du2, int *ipiv, int *info);

FBR_EXPORT int cblas_sgttrs(int layout, int trans, int n, int nrhs, const float *dl, const float *d, const float *du, const float *du2, const int *ipiv, float *b, int ldb, int *info);
FBR_EXPORT int cblas_dgttrs(int layout, int trans, int n, int nrhs, const double *dl, const double *d, const double *du, const double *du2, const int *ipiv, double *b, int ldb, int *info);
FBR_EXPORT int cblas_cgttrs(int layout, int trans, int n, int nrhs, const float_complex *dl, const float_complex *d, const float_complex *du, const float_complex *du2, const int *ipiv, float_complex *b, int ldb, int *info);
FBR_EXPORT int cblas_zgttrs(int layout, int trans, int n, int nrhs, const double_complex *dl, const double_complex *d, const double_complex *du, const double_complex *du2, const int *ipiv, double_complex *b, int ldb, int *info);

/* =========================================================================
 * PTTRF / PTTRS: L*D*L^T/L^H factorization and solve for SPD/HPD tridiagonal.
 * ========================================================================= */
FBR_EXPORT int cblas_spttrf(int layout, int n, float  *d, float  *e, int *info);
FBR_EXPORT int cblas_dpttrf(int layout, int n, double *d, double *e, int *info);
FBR_EXPORT int cblas_cpttrf(int layout, int n, float  *d, float_complex  *e, int *info);
FBR_EXPORT int cblas_zpttrf(int layout, int n, double *d, double_complex *e, int *info);

FBR_EXPORT int cblas_spttrs(int layout, int n, int nrhs, const float  *d, const float  *e, float  *b, int ldb, int *info);
FBR_EXPORT int cblas_dpttrs(int layout, int n, int nrhs, const double *d, const double *e, double *b, int ldb, int *info);
FBR_EXPORT int cblas_cpttrs(int layout, int uplo, int n, int nrhs, const float  *d, const float_complex  *e, float_complex  *b, int ldb, int *info);
FBR_EXPORT int cblas_zpttrs(int layout, int uplo, int n, int nrhs, const double *d, const double_complex *e, double_complex *b, int ldb, int *info);

/* =========================================================================
 * CGBTRS / ZGBTRS: solve banded LU system (C/Z complex variants).
 * S/D variants live in lapack_drivers_cblas_wrappers.c with char-based conv.
 * ========================================================================= */
FBR_EXPORT int cblas_cgbtrs(int layout, int trans, int n, int kl, int ku, int nrhs,
                             const float_complex *AB, int ldab, const int *ipiv,
                             float_complex *B, int ldb);
FBR_EXPORT int cblas_zgbtrs(int layout, int trans, int n, int kl, int ku, int nrhs,
                             const double_complex *AB, int ldab, const int *ipiv,
                             double_complex *B, int ldb);

/* =========================================================================
 * SPBTRF / DPBTRF / CPBTRF / ZPBTRF: banded Cholesky factorization.
 * ========================================================================= */
FBR_EXPORT int cblas_spbtrf(int layout, int uplo, int n, int kd, float *AB, int ldab);
FBR_EXPORT int cblas_dpbtrf(int layout, int uplo, int n, int kd, double *AB, int ldab);
FBR_EXPORT int cblas_cpbtrf(int layout, int uplo, int n, int kd, float_complex *AB, int ldab);
FBR_EXPORT int cblas_zpbtrf(int layout, int uplo, int n, int kd, double_complex *AB, int ldab);

/* =========================================================================
 * SPBTRS / DPBTRS / CPBTRS / ZPBTRS: banded Cholesky solve.
 * ========================================================================= */
FBR_EXPORT int cblas_spbtrs(int layout, int uplo, int n, int kd, int nrhs,
                             const float *AB, int ldab, float *B, int ldb);
FBR_EXPORT int cblas_dpbtrs(int layout, int uplo, int n, int kd, int nrhs,
                             const double *AB, int ldab, double *B, int ldb);
FBR_EXPORT int cblas_cpbtrs(int layout, int uplo, int n, int kd, int nrhs,
                             const float_complex *AB, int ldab, float_complex *B, int ldb);
FBR_EXPORT int cblas_zpbtrs(int layout, int uplo, int n, int kd, int nrhs,
                             const double_complex *AB, int ldab, double_complex *B, int ldb);

/* SPPTRF / DPPTRF / CPPTRF / ZPPTRF: packed Cholesky factorization. */
FBR_EXPORT int cblas_spptrf(int layout, int uplo, int n, float           *ap);
FBR_EXPORT int cblas_dpptrf(int layout, int uplo, int n, double          *ap);
FBR_EXPORT int cblas_cpptrf(int layout, int uplo, int n, float_complex   *ap);
FBR_EXPORT int cblas_zpptrf(int layout, int uplo, int n, double_complex  *ap);
/* SPPTRS / DPPTRS / CPPTRS / ZPPTRS: packed Cholesky solve. */
FBR_EXPORT int cblas_spptrs(int layout, int uplo, int n, int nrhs,
                             const float           *ap, float           *b, int ldb);
FBR_EXPORT int cblas_dpptrs(int layout, int uplo, int n, int nrhs,
                             const double          *ap, double          *b, int ldb);
FBR_EXPORT int cblas_cpptrs(int layout, int uplo, int n, int nrhs,
                             const float_complex   *ap, float_complex   *b, int ldb);
FBR_EXPORT int cblas_zpptrs(int layout, int uplo, int n, int nrhs,
                             const double_complex  *ap, double_complex  *b, int ldb);

/* SSYTRF / DSYTRF / CSYTRF / ZSYTRF — Symmetric indefinite LDL^T factorization */
FBR_EXPORT int cblas_ssytrf(int layout, int uplo, int n, float *a, int lda, int *ipiv);
FBR_EXPORT int cblas_dsytrf(int layout, int uplo, int n, double *a, int lda, int *ipiv);
FBR_EXPORT int cblas_csytrf(int layout, int uplo, int n, float_complex *a, int lda, int *ipiv);
FBR_EXPORT int cblas_zsytrf(int layout, int uplo, int n, double_complex *a, int lda, int *ipiv);

/* CHETRF / ZHETRF — Hermitian indefinite LDL^H factorization */
FBR_EXPORT int cblas_chetrf(int layout, int uplo, int n, float_complex *a, int lda, int *ipiv);
FBR_EXPORT int cblas_zhetrf(int layout, int uplo, int n, double_complex *a, int lda, int *ipiv);

/* CSYTRI / ZSYTRI — Complex symmetric matrix inversion after LDL^T factorization */
FBR_EXPORT void cblas_csytri(char uplo, int n, float_complex *a, int lda, const int *ipiv, float_complex *work, int *info);
FBR_EXPORT void cblas_zsytri(char uplo, int n, double_complex *a, int lda, const int *ipiv, double_complex *work, int *info);

/* SSYCON / DSYCON / CSYCON / ZSYCON — Symmetric condition number estimation */
FBR_EXPORT int cblas_ssycon(int layout, int uplo, int n, const float *a, int lda,
                             const int *ipiv, float anorm, float *rcond, float *work, int *iwork, int *info);
FBR_EXPORT int cblas_dsycon(int layout, int uplo, int n, const double *a, int lda,
                             const int *ipiv, double anorm, double *rcond, double *work, int *iwork, int *info);
FBR_EXPORT int cblas_csycon(int layout, int uplo, int n, const float_complex *a, int lda,
                             const int *ipiv, float anorm, float *rcond, float_complex *work, int *info);
FBR_EXPORT int cblas_zsycon(int layout, int uplo, int n, const double_complex *a, int lda,
                             const int *ipiv, double anorm, double *rcond, double_complex *work, int *info);

/* CHECON / ZHECON — Hermitian condition number estimation */
FBR_EXPORT int cblas_checon(int layout, int uplo, int n, const float_complex *a, int lda,
                             const int *ipiv, float anorm, float *rcond, float_complex *work, int *info);
FBR_EXPORT int cblas_zhecon(int layout, int uplo, int n, const double_complex *a, int lda,
                             const int *ipiv, double anorm, double *rcond, double_complex *work, int *info);

/* SPOCON / DPOCON / CPOCON / ZPOCON — Pos-def Cholesky condition number estimation */
FBR_EXPORT int cblas_spocon(char uplo, int n, const float *a, int lda, float anorm, float *rcond, float *work,
                            int *iwork, int *info);
FBR_EXPORT int cblas_dpocon(char uplo, int n, const double *a, int lda, double anorm, double *rcond, double *work,
                            int *iwork, int *info);
FBR_EXPORT int cblas_cpocon(char uplo, int n, const float_complex *a, int lda, float anorm, float *rcond, float *rwork,
                            int *info);
FBR_EXPORT int cblas_zpocon(char uplo, int n, const double_complex *a, int lda, double anorm, double *rcond,
                            double *rwork, int *info);

/* SGECON / DGECON / CGECON / ZGECON — General LU-factored matrix condition number */
FBR_EXPORT int cblas_sgecon(char norm, int n, const float *a, int lda, float anorm, float *rcond, float *work,
                            int *iwork, int *info);
FBR_EXPORT int cblas_dgecon(char norm, int n, const double *a, int lda, double anorm, double *rcond, double *work,
                            int *iwork, int *info);
FBR_EXPORT int cblas_cgecon(char norm, int n, const float_complex *a, int lda, float anorm, float *rcond,
                            float_complex *work, float *rwork, int *info);
FBR_EXPORT int cblas_zgecon(char norm, int n, const double_complex *a, int lda, double anorm, double *rcond,
                            double_complex *work, double *rwork, int *info);

/* STRCON / DTRCON / CTRCON / ZTRCON — Full triangular matrix condition number */
FBR_EXPORT int cblas_strcon(char norm, char uplo, char diag, int n, const float *a, int lda, float *rcond, float *work,
                            int *iwork, int *info);
FBR_EXPORT int cblas_dtrcon(char norm, char uplo, char diag, int n, const double *a, int lda, double *rcond,
                            double *work, int *iwork, int *info);
FBR_EXPORT int cblas_ctrcon(char norm, char uplo, char diag, int n, const float_complex *a, int lda, float *rcond,
                            float_complex *work, float *rwork, int *info);
FBR_EXPORT int cblas_ztrcon(char norm, char uplo, char diag, int n, const double_complex *a, int lda, double *rcond,
                            double_complex *work, double *rwork, int *info);

/* STBCON / DTBCON / CTBCON / ZTBCON — Banded triangular matrix condition number */
FBR_EXPORT int cblas_stbcon(char norm, char uplo, char diag, int n, int kd, const float *ab, int ldab, float *rcond,
                            float *work, int *iwork, int *info);
FBR_EXPORT int cblas_dtbcon(char norm, char uplo, char diag, int n, int kd, const double *ab, int ldab, double *rcond,
                            double *work, int *iwork, int *info);
FBR_EXPORT int cblas_ctbcon(char norm, char uplo, char diag, int n, int kd, const float_complex *ab, int ldab,
                            float *rcond, float_complex *work, float *rwork, int *info);
FBR_EXPORT int cblas_ztbcon(char norm, char uplo, char diag, int n, int kd, const double_complex *ab, int ldab,
                            double *rcond, double_complex *work, double *rwork, int *info);

/* STPCON / DTPCON / CTPCON / ZTPCON — Packed triangular matrix condition number */
FBR_EXPORT int cblas_stpcon(char norm, char uplo, char diag, int n, const float *ap, float *rcond, float *work,
                            int *iwork, int *info);
FBR_EXPORT int cblas_dtpcon(char norm, char uplo, char diag, int n, const double *ap, double *rcond, double *work,
                            int *iwork, int *info);
FBR_EXPORT int cblas_ctpcon(char norm, char uplo, char diag, int n, const float_complex *ap, float *rcond,
                            float_complex *work, float *rwork, int *info);
FBR_EXPORT int cblas_ztpcon(char norm, char uplo, char diag, int n, const double_complex *ap, double *rcond,
                            double_complex *work, double *rwork, int *info);

/* ---- GBEQU: general banded equilibration ---- */
FBR_EXPORT int cblas_sgbequ(int m, int n, int kl, int ku, const float *ab, int ldab, float *r, float *c, float *rowcnd,
                            float *colcnd, float *amax, int *info);
FBR_EXPORT int cblas_dgbequ(int m, int n, int kl, int ku, const double *ab, int ldab, double *r, double *c,
                            double *rowcnd, double *colcnd, double *amax, int *info);
FBR_EXPORT int cblas_cgbequ(int m, int n, int kl, int ku, const float_complex *ab, int ldab, float *r, float *c,
                            float *rowcnd, float *colcnd, float *amax, int *info);
FBR_EXPORT int cblas_zgbequ(int m, int n, int kl, int ku, const double_complex *ab, int ldab, double *r, double *c,
                            double *rowcnd, double *colcnd, double *amax, int *info);

/* ---- GEEQU: general dense equilibration ---- */
FBR_EXPORT int cblas_sgeequ(int m, int n, const float *a, int lda, float *r, float *c, float *rowcnd, float *colcnd,
                            float *amax, int *info);
FBR_EXPORT int cblas_dgeequ(int m, int n, const double *a, int lda, double *r, double *c, double *rowcnd,
                            double *colcnd, double *amax, int *info);
FBR_EXPORT int cblas_cgeequ(int m, int n, const float_complex *a, int lda, float *r, float *c, float *rowcnd,
                            float *colcnd, float *amax, int *info);
FBR_EXPORT int cblas_zgeequ(int m, int n, const double_complex *a, int lda, double *r, double *c, double *rowcnd,
                            double *colcnd, double *amax, int *info);

/* ---- PBEQU: PD banded equilibration ---- */
FBR_EXPORT int cblas_spbequ(char uplo, int n, int kd, const float *ab, int ldab, float *s, float *scond, float *amax,
                            int *info);
FBR_EXPORT int cblas_dpbequ(char uplo, int n, int kd, const double *ab, int ldab, double *s, double *scond,
                            double *amax, int *info);
FBR_EXPORT int cblas_cpbequ(char uplo, int n, int kd, const float_complex *ab, int ldab, float *s, float *scond,
                            float *amax, int *info);
FBR_EXPORT int cblas_zpbequ(char uplo, int n, int kd, const double_complex *ab, int ldab, double *s, double *scond,
                            double *amax, int *info);

/* ---- POEQU: PD dense equilibration ---- */
FBR_EXPORT int cblas_spoequ(int n, const float *a, int lda, float *s, float *scond, float *amax, int *info);
FBR_EXPORT int cblas_dpoequ(int n, const double *a, int lda, double *s, double *scond, double *amax, int *info);
FBR_EXPORT int cblas_cpoequ(int n, const float_complex *a, int lda, float *s, float *scond, float *amax, int *info);
FBR_EXPORT int cblas_zpoequ(int n, const double_complex *a, int lda, double *s, double *scond, double *amax, int *info);

/* ---- PPEQU: PD packed equilibration ---- */
FBR_EXPORT int cblas_sppequ(char uplo, int n, const float *ap, float *s, float *scond, float *amax, int *info);
FBR_EXPORT int cblas_dppequ(char uplo, int n, const double *ap, double *s, double *scond, double *amax, int *info);
FBR_EXPORT int cblas_cppequ(char uplo, int n, const float_complex *ap, float *s, float *scond, float *amax, int *info);
FBR_EXPORT int cblas_zppequ(char uplo, int n, const double_complex *ap, double *s, double *scond, double *amax,
                            int *info);

/* ---- GBCON: general banded condition number ---- */
FBR_EXPORT int cblas_sgbcon(char norm, int n, int kl, int ku, const float *ab, int ldab, const int *ipiv, float anorm,
                            float *rcond, float *work, int *iwork, int *info);
FBR_EXPORT int cblas_dgbcon(char norm, int n, int kl, int ku, const double *ab, int ldab, const int *ipiv, double anorm,
                            double *rcond, double *work, int *iwork, int *info);
FBR_EXPORT int cblas_cgbcon(char norm, int n, int kl, int ku, const float_complex *ab, int ldab, const int *ipiv,
                            float anorm, float *rcond, float_complex *work, float *rwork, int *info);
FBR_EXPORT int cblas_zgbcon(char norm, int n, int kl, int ku, const double_complex *ab, int ldab, const int *ipiv,
                            double anorm, double *rcond, double_complex *work, double *rwork, int *info);

/* ---- PBCON: PD banded condition number ---- */
FBR_EXPORT int cblas_spbcon(char uplo, int n, int kd, const float *ab, int ldab, float anorm, float *rcond, float *work,
                            int *iwork, int *info);
FBR_EXPORT int cblas_dpbcon(char uplo, int n, int kd, const double *ab, int ldab, double anorm, double *rcond,
                            double *work, int *iwork, int *info);
FBR_EXPORT int cblas_cpbcon(char uplo, int n, int kd, const float_complex *ab, int ldab, float anorm, float *rcond,
                            float_complex *work, float *rwork, int *info);
FBR_EXPORT int cblas_zpbcon(char uplo, int n, int kd, const double_complex *ab, int ldab, double anorm, double *rcond,
                            double_complex *work, double *rwork, int *info);

/* ---- GTCON: general tridiagonal condition number ---- */
FBR_EXPORT int cblas_sgtcon(char norm, int n, const float *dl, const float *d, const float *du, const float *du2,
                            const int *ipiv, float anorm, float *rcond, float *work, int *iwork, int *info);
FBR_EXPORT int cblas_dgtcon(char norm, int n, const double *dl, const double *d, const double *du, const double *du2,
                            const int *ipiv, double anorm, double *rcond, double *work, int *iwork, int *info);
FBR_EXPORT int cblas_cgtcon(char norm, int n, const float_complex *dl, const float_complex *d, const float_complex *du,
                            const float_complex *du2, const int *ipiv, float anorm, float *rcond, float_complex *work,
                            int *info);
FBR_EXPORT int cblas_zgtcon(char norm, int n, const double_complex *dl, const double_complex *d,
                            const double_complex *du, const double_complex *du2, const int *ipiv, double anorm,
                            double *rcond, double_complex *work, int *info);

/* ---- PTCON: PD tridiagonal condition number ---- */
FBR_EXPORT int cblas_sptcon(int n, const float *d, const float *e, float anorm, float *rcond, float *work, int *info);
FBR_EXPORT int cblas_dptcon(int n, const double *d, const double *e, double anorm, double *rcond, double *work,
                            int *info);
FBR_EXPORT int cblas_cptcon(int n, const float *d, const float_complex *e, float anorm, float *rcond, float *rwork,
                            int *info);
FBR_EXPORT int cblas_zptcon(int n, const double *d, const double_complex *e, double anorm, double *rcond, double *rwork,
                            int *info);

/* ---- SYRFS: complex symmetric iterative refinement (c/z) ---- */
FBR_EXPORT int cblas_csyrfs(int layout, int uplo, int n, int nrhs,
    float _Complex *a, int lda, float _Complex *af, int ldaf, int *ipiv,
    float _Complex *b, int ldb, float _Complex *x, int ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork);
FBR_EXPORT int cblas_zsyrfs(int layout, int uplo, int n, int nrhs,
    double _Complex *a, int lda, double _Complex *af, int ldaf, int *ipiv,
    double _Complex *b, int ldb, double _Complex *x, int ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork);

/* ---- PORFS: complex PD iterative refinement (c/z) ---- */
FBR_EXPORT int cblas_cporfs(int layout, int uplo, int n, int nrhs,
    float _Complex *a, int lda, float _Complex *af, int ldaf,
    float _Complex *b, int ldb, float _Complex *x, int ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork);
FBR_EXPORT int cblas_zporfs(int layout, int uplo, int n, int nrhs,
    double _Complex *a, int lda, double _Complex *af, int ldaf,
    double _Complex *b, int ldb, double _Complex *x, int ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork);

/* ---- PPRFS: complex PD packed iterative refinement (c/z) ---- */
FBR_EXPORT int cblas_cpprfs(int layout, int uplo, int n, int nrhs,
    float _Complex *ap, float _Complex *afp,
    float _Complex *b, int ldb, float _Complex *x, int ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork);
FBR_EXPORT int cblas_zpprfs(int layout, int uplo, int n, int nrhs,
    double _Complex *ap, double _Complex *afp,
    double _Complex *b, int ldb, double _Complex *x, int ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork);


/* ---- HERFS: Hermitian full matrix iterative refinement (c/z) ---- */
FBR_EXPORT int cblas_cherfs(int layout, int uplo, int n, int nrhs,
    float _Complex *a, int lda, float _Complex *af, int ldaf, int *ipiv,
    float _Complex *b, int ldb, float _Complex *x, int ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork);
FBR_EXPORT int cblas_zherfs(int layout, int uplo, int n, int nrhs,
    double _Complex *a, int lda, double _Complex *af, int ldaf, int *ipiv,
    double _Complex *b, int ldb, double _Complex *x, int ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork);

/* ---- HPRFS: Hermitian packed iterative refinement (c/z) ---- */
FBR_EXPORT int cblas_chprfs(int layout, int uplo, int n, int nrhs,
    float _Complex *ap, float _Complex *afp, int *ipiv,
    float _Complex *b, int ldb, float _Complex *x, int ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork);
FBR_EXPORT int cblas_zhprfs(int layout, int uplo, int n, int nrhs,
    double _Complex *ap, double _Complex *afp, int *ipiv,
    double _Complex *b, int ldb, double _Complex *x, int ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork);

/* ---- GERFS: complex general iterative refinement (c/z) */
int cblas_cgerfs(int layout, int trans, int n, int nrhs,
    float _Complex *a, int lda, float _Complex *af, int ldaf, int *ipiv,
    float _Complex *b, int ldb, float _Complex *x, int ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork);
int cblas_zgerfs(int layout, int trans, int n, int nrhs,
    double _Complex *a, int lda, double _Complex *af, int ldaf, int *ipiv,
    double _Complex *b, int ldb, double _Complex *x, int ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork);

/* ---- GBRFS: complex banded general iterative refinement (c/z) */
int cblas_cgbrfs(int layout, int trans, int n, int kl, int ku, int nrhs,
    float _Complex *ab, int ldab, float _Complex *afb, int ldafb, int *ipiv,
    float _Complex *b, int ldb, float _Complex *x, int ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork);
int cblas_zgbrfs(int layout, int trans, int n, int kl, int ku, int nrhs,
    double _Complex *ab, int ldab, double _Complex *afb, int ldafb, int *ipiv,
    double _Complex *b, int ldb, double _Complex *x, int ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork);
/* ---- TRRFS: complex triangular iterative refinement (c/z) */
int cblas_ctrrfs(int layout, int uplo, int trans, int diag, int n, int nrhs,
    float _Complex *a, int lda, float _Complex *b, int ldb,
    float _Complex *x, int ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork);
int cblas_ztrrfs(int layout, int uplo, int trans, int diag, int n, int nrhs,
    double _Complex *a, int lda, double _Complex *b, int ldb,
    double _Complex *x, int ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork);

/* ---- TBRFS: complex banded triangular iterative refinement (c/z) */
int cblas_ctbrfs(int layout, int uplo, int trans, int diag, int n, int kd, int nrhs,
    float _Complex *ab, int ldab, float _Complex *b, int ldb,
    float _Complex *x, int ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork);
int cblas_ztbrfs(int layout, int uplo, int trans, int diag, int n, int kd, int nrhs,
    double _Complex *ab, int ldab, double _Complex *b, int ldb,
    double _Complex *x, int ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork);
/* ---- TRRFS: real triangular iterative refinement (s/d) */
int cblas_strrfs(int layout, int uplo, int trans, int diag, int n, int nrhs,
    float *a, int lda, float *b, int ldb, float *x, int ldx,
    float *ferr, float *berr, float *work, int *iwork);
int cblas_dtrrfs(int layout, int uplo, int trans, int diag, int n, int nrhs,
    double *a, int lda, double *b, int ldb, double *x, int ldx,
    double *ferr, double *berr, double *work, int *iwork);

/* ---- TBRFS: real banded triangular iterative refinement (s/d) */
int cblas_stbrfs(int layout, int uplo, int trans, int diag, int n, int kd, int nrhs,
    float *ab, int ldab, float *b, int ldb, float *x, int ldx,
    float *ferr, float *berr, float *work, int *iwork);
int cblas_dtbrfs(int layout, int uplo, int trans, int diag, int n, int kd, int nrhs,
    double *ab, int ldab, double *b, int ldb, double *x, int ldx,
    double *ferr, double *berr, double *work, int *iwork);
/* Batch 21: sporfs/dporfs/spprfs/dpprfs/ssyrfs/ssprfs */
FBR_EXPORT int cblas_sporfs(int layout, int uplo, int n, int nrhs, float *a, int lda, float *af, int ldaf, float *b, int ldb, float *x, int ldx, float *ferr, float *berr, float *work, int *iwork);
FBR_EXPORT int cblas_dporfs(int layout, int uplo, int n, int nrhs, double *a, int lda, double *af, int ldaf, double *b, int ldb, double *x, int ldx, double *ferr, double *berr, double *work, int *iwork);
FBR_EXPORT int cblas_spprfs(int layout, int uplo, int n, int nrhs, float *ap, float *afp, float *b, int ldb, float *x, int ldx, float *ferr, float *berr, float *work, int *iwork);
FBR_EXPORT int cblas_dpprfs(int layout, int uplo, int n, int nrhs, double *ap, double *afp, double *b, int ldb, double *x, int ldx, double *ferr, double *berr, double *work, int *iwork);
FBR_EXPORT int cblas_ssyrfs(int layout, int uplo, int n, int nrhs, float *a, int lda, float *af, int ldaf, int *ipiv, float *b, int ldb, float *x, int ldx, float *ferr, float *berr, float *work, int *iwork);
FBR_EXPORT int cblas_ssprfs(int layout, int uplo, int n, int nrhs, float *ap, float *afp, int *ipiv, float *b, int ldb, float *x, int ldx, float *ferr, float *berr, float *work, int *iwork);
/* Batch 22: spbrfs/dpbrfs/cpbrfs/zpbrfs */
FBR_EXPORT int cblas_spbrfs(int layout, int uplo, int n, int kd, int nrhs, float *ab, int ldab, float *afb, int ldafb, float *b, int ldb, float *x, int ldx, float *ferr, float *berr, float *work, int *iwork);
FBR_EXPORT int cblas_dpbrfs(int layout, int uplo, int n, int kd, int nrhs, double *ab, int ldab, double *afb, int ldafb, double *b, int ldb, double *x, int ldx, double *ferr, double *berr, double *work, int *iwork);
FBR_EXPORT int cblas_cpbrfs(int layout, int uplo, int n, int kd, int nrhs, float _Complex *ab, int ldab, float _Complex *afb, int ldafb, float _Complex *b, int ldb, float _Complex *x, int ldx, float *ferr, float *berr, float _Complex *work, float *rwork);
FBR_EXPORT int cblas_zpbrfs(int layout, int uplo, int n, int kd, int nrhs, double _Complex *ab, int ldab, double _Complex *afb, int ldafb, double _Complex *b, int ldb, double _Complex *x, int ldx, double *ferr, double *berr, double _Complex *work, double *rwork);
/* Batch 23: cgtrfs/zgtrfs/cptrfs/zptrfs */
FBR_EXPORT int cblas_cgtrfs(int layout, int trans, int n, int nrhs, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *dlf, float _Complex *df, float _Complex *duf, float _Complex *du2, int *ipiv, float _Complex *b, int ldb, float _Complex *x, int ldx, float *ferr, float *berr, float _Complex *work, float *rwork);
FBR_EXPORT int cblas_zgtrfs(int layout, int trans, int n, int nrhs, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *dlf, double _Complex *df, double _Complex *duf, double _Complex *du2, int *ipiv, double _Complex *b, int ldb, double _Complex *x, int ldx, double *ferr, double *berr, double _Complex *work, double *rwork);
FBR_EXPORT int cblas_cptrfs(int layout, int uplo, int n, int nrhs, float *d, float _Complex *e, float *df, float _Complex *ef, float _Complex *b, int ldb, float _Complex *x, int ldx, float *ferr, float *berr, float _Complex *work, float *rwork);
FBR_EXPORT int cblas_zptrfs(int layout, int uplo, int n, int nrhs, double *d, double _Complex *e, double *df, double _Complex *ef, double _Complex *b, int ldb, double _Complex *x, int ldx, double *ferr, double *berr, double _Complex *work, double *rwork);

/* Generated null stub declarations */
FBR_EXPORT void cblas_dlarfb(int layout, char side, char trans, char direct, char storev, int m, int n, int k, double * v, int ldv, double * t, int ldt, double * c, int ldc, double * work, int ldwork);
FBR_EXPORT void cblas_slaqps(int layout, int m, int n, int offset, int nb, int * kb, float * a, int lda, int * jpvt, float * tau, float * vn1, float * vn2, float * auxv, float * f, int ldf);
FBR_EXPORT void cblas_slarfb(int layout, char side, char trans, char direct, char storev, int m, int n, int k, float * v, int ldv, float * t, int ldt, float * c, int ldc, float * work, int ldwork);
FBR_EXPORT int cblas_ssyequb(int layout, int uplo, int n, float * a, int lda, float * s, float * scond, float * amax, float * work);
FBR_EXPORT int cblas_dsyequb(int layout, int uplo, int n, double * a, int lda, double * s, double * scond, double * amax, double * work);
FBR_EXPORT int cblas_cheequb(int layout, int uplo, int n, const float_complex * a, int lda, float * s, float * scond, float * amax, float_complex * work);
FBR_EXPORT int cblas_zheequb(int layout, int uplo, int n, double_complex * a, int lda, double * s, double * scond, double * amax, double_complex * work);

/* =========================================================================
 * LAPACKE_-style wrappers: int layout, char uplo ('U'/'L'), no workspace.
 * These match the LAPACKE standard used by MKL, OpenBLAS, and AOCL.
 * ========================================================================= */

/* LAPACKE_SYTRF / LAPACKE_HETRF */
FBR_EXPORT int LAPACKE_ssytrf(int layout, char uplo, int n, float *a, int lda, int *ipiv);
FBR_EXPORT int LAPACKE_dsytrf(int layout, char uplo, int n, double *a, int lda, int *ipiv);
FBR_EXPORT int LAPACKE_csytrf(int layout, char uplo, int n, float_complex *a, int lda, int *ipiv);
FBR_EXPORT int LAPACKE_zsytrf(int layout, char uplo, int n, double_complex *a, int lda, int *ipiv);
FBR_EXPORT int LAPACKE_chetrf(int layout, char uplo, int n, float_complex *a, int lda, int *ipiv);
FBR_EXPORT int LAPACKE_zhetrf(int layout, char uplo, int n, double_complex *a, int lda, int *ipiv);

/* LAPACKE_SYEVD / LAPACKE_HEEVD */
FBR_EXPORT int LAPACKE_ssyevd(int layout, char jobz, char uplo, int n, float *a, int lda, float *w);
FBR_EXPORT int LAPACKE_dsyevd(int layout, char jobz, char uplo, int n, double *a, int lda, double *w);
FBR_EXPORT int LAPACKE_cheevd(int layout, char jobz, char uplo, int n, float_complex *a, int lda, float *w);
FBR_EXPORT int LAPACKE_zheevd(int layout, char jobz, char uplo, int n, double_complex *a, int lda, double *w);

/* LAPACKE_SYSV / LAPACKE_HESV */
FBR_EXPORT int LAPACKE_ssysv(int layout, char uplo, int n, int nrhs, float *a, int lda, int *ipiv, float *b, int ldb);
FBR_EXPORT int LAPACKE_dsysv(int layout, char uplo, int n, int nrhs, double *a, int lda, int *ipiv, double *b, int ldb);
FBR_EXPORT int LAPACKE_chesv(int layout, char uplo, int n, int nrhs, float_complex *a, int lda, int *ipiv,
                             float_complex *b, int ldb);
FBR_EXPORT int LAPACKE_zhesv(int layout, char uplo, int n, int nrhs, double_complex *a, int lda, int *ipiv,
                             double_complex *b, int ldb);
FBR_EXPORT int LAPACKE_csysv(int layout, char uplo, int n, int nrhs, float_complex *a, int lda, int *ipiv,
                             float_complex *b, int ldb);
FBR_EXPORT int LAPACKE_zsysv(int layout, char uplo, int n, int nrhs, double_complex *a, int lda, int *ipiv,
                             double_complex *b, int ldb);

#ifdef __cplusplus
}
#endif

#endif /* LAPACK_CBLAS_WRAPPERS_H */