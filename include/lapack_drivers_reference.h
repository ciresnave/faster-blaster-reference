/**
 * @file lapack_drivers_reference.h
 * @brief LAPACK Driver Routines (Reference Implementation Headers)
 *
 * Driver routines are the primary LAPACK interface for solving
 * linear systems, least squares, and eigenvalue problems.
 * They combine lower-level computational routines into
 * complete solution algorithms.
 *
 * Driver categories:
 * - Linear System Solvers: General, Banded, Tridiagonal, SPD, Indefinite
 * - Least Squares Solvers: QR, SVD, Complete Orthogonal Factorization
 * - Eigenvalue Solvers: Symmetric/Hermitian, General Non-symmetric
 * - SVD: Full and Partial
 * - Generalized Eigenvalue: SPD, Non-symmetric
 * - Generalized SVD: GSVD factorization
 *
 * Phase: Skeleton headers (will be populated with implementations)
 * Current: 251 operation forward declarations across 12 solver families
 */

#ifndef LAPACK_DRIVERS_REFERENCE_H
#define LAPACK_DRIVERS_REFERENCE_H

#include "fbr_export.h"
#ifdef __cplusplus
extern "C" {
#endif

/**
 * Linear System Solver family (86 operations)
 * GESV family: General Linear System
 * GBSV family: General Banded Linear System
 * GTSV family: General Tridiagonal Linear System
 * POSV family: Positive Definite Linear System
 * PPSV family: Positive Definite Packed Linear System
 * PBSV family: Positive Definite Banded Linear System
 * PTSV family: Positive Definite Tridiagonal Linear System
 * SYSV family: Symmetric Indefinite Linear System
 * HESV family: Hermitian Indefinite Linear System (complex only)
 * SPSV family: Symmetric Packed Indefinite Linear System
 * HPSV family: Hermitian Packed Indefinite Linear System (complex only)
 */
void cptsv_(int *n, int *nrhs, float *d, float _Complex *e, float _Complex *b, int *ldb, int *info);
void zptsv_(int *n, int *nrhs, double *d, double _Complex *e, double _Complex *b, int *ldb, int *info);
void cptsvx_(char *fact, int *n, int *nrhs, float *d, float _Complex *e, float *df, float _Complex *ef,
             float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr,
             float _Complex *work, float *rwork, int *info);
void zptsvx_(char *fact, int *n, int *nrhs, double *d, double _Complex *e, double *df, double _Complex *ef,
             double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr, double *berr,
             double _Complex *work, double *rwork, int *info);
void sptsv_(const int *n, const int *nrhs, float *d, float *e, float *b, const int *ldb, int *info);
void dptsv_(const int *n, const int *nrhs, double *d, double *e, double *b, const int *ldb, int *info);
void sptsvx_(char *fact, int *n, int *nrhs, float *d, float *e, float *df, float *ef, float *b, int *ldb, float *x,
             int *ldx, float *rcond, float *ferr, float *berr, float *work, int *info);
void dptsvx_(char *fact, int *n, int *nrhs, double *d, double *e, double *df, double *ef, double *b, int *ldb,
             double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *info);
void sgesv_(int *n, int *nrhs, float *a, int *lda, int *ipiv, float *b, int *ldb, int *info);
void dgesv_(int *n, int *nrhs, double *a, int *lda, int *ipiv, double *b, int *ldb, int *info);
void cgesv_(int *n, int *nrhs, float _Complex *a, int *lda, int *ipiv, float _Complex *b, int *ldb, int *info);
void zgesv_(int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv, double _Complex *b, int *ldb, int *info);
void sgesvx_(const char *fact, const char *trans, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf,
             int *ipiv, char *equed, float *r, float *c, float *b, int *ldb, float *x, int *ldx, float *rcond,
             float *ferr, float *berr, float *work, int *iwork, int *info);
void dgesvx_(const char *fact, const char *trans, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf,
             int *ipiv, char *equed, double *r, double *c, double *b, int *ldb, double *x, int *ldx, double *rcond,
             double *ferr, double *berr, double *work, int *iwork, int *info);
void cgesvx_(const char *fact, const char *trans, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af,
             int *ldaf, int *ipiv, char *equed, float *r, float *c, float _Complex *b, int *ldb, float _Complex *x,
             int *ldx, float *rcond, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void zgesvx_(const char *fact, const char *trans, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af,
             int *ldaf, int *ipiv, char *equed, double *r, double *c, double _Complex *b, int *ldb, double _Complex *x,
             int *ldx, double *rcond, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void chpsv_(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb, int *info);
void zhpsv_(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb, int *info);
void chpsvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, int *ipiv,
             float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr,
             float _Complex *work, float *rwork, int *info);
void zhpsvx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, int *ipiv,
             double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr, double *berr,
             double _Complex *work, double *rwork, int *info);
void sppsv_(char *uplo, int *n, int *nrhs, float *ap, float *b, int *ldb, int *info);
void dppsv_(char *uplo, int *n, int *nrhs, double *ap, double *b, int *ldb, int *info);
void cppsv_(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *b, int *ldb, int *info);
void zppsv_(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *b, int *ldb, int *info);
void sppsvx_(char *fact, char *uplo, int *n, int *nrhs, float *ap, float *afp, char *equed, float *s, float *b,
             int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);
void dppsvx_(char *fact, char *uplo, int *n, int *nrhs, double *ap, double *afp, char *equed, double *s, double *b,
             int *ldb, double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *iwork,
             int *info);
void cppsvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, char *equed, float *s,
             float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr,
             float _Complex *work, float *rwork, int *info);
void zppsvx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, char *equed,
             double *s, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr,
             double *berr, double _Complex *work, double *rwork, int *info);
void chesv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, int *ipiv, float _Complex *b, int *ldb,
            float _Complex *work, int *lwork, int *info);
void zhesv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv, double _Complex *b, int *ldb,
            double _Complex *work, int *lwork, int *info);
void chesvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf,
             int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr,
             float *berr, float _Complex *work, int *lwork, float *rwork, int *info);
void zhesvx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf,
             int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr,
             double *berr, double _Complex *work, int *lwork, double *rwork, int *info);
void sgbsv_(int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab, int *ipiv, float *b, int *ldb, int *info);
void dgbsv_(int *n, int *kl, int *ku, int *nrhs, double *ab, int *ldab, int *ipiv, double *b, int *ldb, int *info);
void cgbsv_(int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *ldab, int *ipiv, float _Complex *b, int *ldb,
            int *info);
void zgbsv_(int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *ldab, int *ipiv, double _Complex *b,
            int *ldb, int *info);
void sgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb,
             int *ipiv, char *equed, float *r_vec, float *c_vec, float *b, int *ldb, float *x, int *ldx, float *rcond,
             float *ferr, float *berr, float *work, int *iwork, int *info);
void dgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs, double *ab, int *ldab, double *afb,
             int *ldafb, int *ipiv, char *equed, double *r_vec, double *c_vec, double *b, int *ldb, double *x, int *ldx,
             double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info);
void cgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *ldab,
             float _Complex *afb, int *ldafb, int *ipiv, char *equed, float *r_vec, float *c_vec, float _Complex *b,
             int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr, float _Complex *work,
             float *rwork, int *info);
void zgbsvx_(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *ldab,
             double _Complex *afb, int *ldafb, int *ipiv, char *equed, double *r_vec, double *c_vec, double _Complex *b,
             int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr, double *berr, double _Complex *work,
             double *rwork, int *info);
void sposv_(const char *uplo, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, int *info);
void dposv_(const char *uplo, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, int *info);
void cposv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, int *info);
void zposv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb, int *info);
void sposvx_(const char *fact, const char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf,
             char *equed, float *s, float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr,
             float *work, int *iwork, int *info);
void dposvx_(const char *fact, const char *uplo, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf,
             char *equed, double *s, double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr,
             double *berr, double *work, int *iwork, int *info);
void cposvx_(const char *fact, const char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af,
             int *ldaf, char *equed, float *s, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond,
             float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void zposvx_(const char *fact, const char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af,
             int *ldaf, char *equed, double *s, double _Complex *b, int *ldb, double _Complex *x, int *ldx,
             double *rcond, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void spbsv_(const char *uplo, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *b, int *ldb, int *info);
void dpbsv_(const char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *b, int *ldb, int *info);
void cpbsv_(const char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *b, int *ldb,
            int *info);
void zpbsv_(const char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *b, int *ldb,
            int *info);
void spbsvx_(char *fact, char *uplo, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb,
             char *equed, float *s, float *b, int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr,
             float *work, int *iwork, int *info);
void dpbsvx_(char *fact, char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *afb, int *ldafb,
             char *equed, double *s, double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr,
             double *berr, double *work, int *iwork, int *info);
void cpbsvx_(char *fact, char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *afb,
             int *ldafb, char *equed, float *s, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond,
             float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void zpbsvx_(char *fact, char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *afb,
             int *ldafb, char *equed, double *s, double _Complex *b, int *ldb, double _Complex *x, int *ldx,
             double *rcond, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void sspsv_(char *uplo, int *n, int *nrhs, float *ap, int *ipiv, float *b, int *ldb, int *info);
void dspsv_(char *uplo, int *n, int *nrhs, double *ap, int *ipiv, double *b, int *ldb, int *info);
void cspsv_(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb, int *info);
void zspsv_(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb, int *info);
void sspsvx_(char *fact, char *uplo, int *n, int *nrhs, float *ap, float *afp, int *ipiv, float *b, int *ldb, float *x,
             int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);
void dspsvx_(char *fact, char *uplo, int *n, int *nrhs, double *ap, double *afp, int *ipiv, double *b, int *ldb,
             double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info);
void cspsvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, int *ipiv,
             float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr,
             float _Complex *work, float *rwork, int *info);
void zspsvx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, int *ipiv,
             double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr, double *berr,
             double _Complex *work, double *rwork, int *info);
void sgtsv_(int *n, int *nrhs, float *dl, float *d, float *du, float *b, int *ldb, int *info);
void dgtsv_(int *n, int *nrhs, double *dl, double *d, double *du, double *b, int *ldb, int *info);
void cgtsv_(int *n, int *nrhs, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *b, int *ldb,
            int *info);
void zgtsv_(int *n, int *nrhs, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *b,
            int *ldb, int *info);
void sgtsvx_(const char *fact, const char *trans, const int *n, const int *nrhs, const float *dl, const float *d,
             const float *du, float *dlf, float *df, float *duf, float *du2, int *ipiv, const float *b, const int *ldb,
             float *x, const int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);
void dgtsvx_(const char *fact, const char *trans, const int *n, const int *nrhs, const double *dl, const double *d,
             const double *du, double *dlf, double *df, double *duf, double *du2, int *ipiv, const double *b,
             const int *ldb, double *x, const int *ldx, double *rcond, double *ferr, double *berr, double *work,
             int *iwork, int *info);
void cgtsvx_(char *fact, char *trans, int *n, int *nrhs, float _Complex *dl, float _Complex *d, float _Complex *du,
             float _Complex *dlf, float _Complex *df, float _Complex *duf, float _Complex *du2, int *ipiv,
             float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr,
             float _Complex *work, float *rwork, int *info);
void zgtsvx_(char *fact, char *trans, int *n, int *nrhs, double _Complex *dl, double _Complex *d, double _Complex *du,
             double _Complex *dlf, double _Complex *df, double _Complex *duf, double _Complex *du2, int *ipiv,
             double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr, double *berr,
             double _Complex *work, double *rwork, int *info);
void ssysv_(const char *uplo, int *n, int *nrhs, float *a, int *lda, int *ipiv, float *b, int *ldb, float *work,
            int *lwork, int *info);
void dsysv_(const char *uplo, int *n, int *nrhs, double *a, int *lda, int *ipiv, double *b, int *ldb, double *work,
            int *lwork, int *info);
void csysv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, int *ipiv, float _Complex *b, int *ldb,
            float _Complex *work, int *lwork, int *info);
void zsysv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv, double _Complex *b, int *ldb,
            double _Complex *work, int *lwork, int *info);
void ssysvx_(char *fact, char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv, float *b,
             int *ldb, float *x, int *ldx, float *rcond, float *ferr, float *berr, float *work, int *lwork, int *iwork,
             int *info);
void dsysvx_(char *fact, char *uplo, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, int *ipiv,
             double *b, int *ldb, double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work,
             int *lwork, int *iwork, int *info);
void csysvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf,
             int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr,
             float *berr, float _Complex *work, int *lwork, int *info);
void zsysvx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf,
             int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr,
             double *berr, double _Complex *work, int *lwork, double *rwork, int *info);
void ssysvxx_(char *fact, char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv,
              char *equed, float *s, float *b, int *ldb, float *x, int *ldx, float *rcond, float *rpvgrw, float *berr,
              int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *nparams, float *params, float *work,
              int *iwork, int *info);
void dsysvxx_(char *fact, char *uplo, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, int *ipiv,
              char *equed, double *s, double *b, int *ldb, double *x, int *ldx, double *rcond, double *rpvgrw,
              double *berr, int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp, int *nparams, double *params,
              double *work, int *iwork, int *info);
void csysvxx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf,
              int *ipiv, char *equed, float *s, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond,
              float *rpvgrw, float *berr, int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *nparams,
              float *params, float _Complex *work, float *rwork, int *info);
void zsysvxx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf,
              int *ipiv, char *equed, double *s, double _Complex *b, int *ldb, double _Complex *x, int *ldx,
              double *rcond, double *rpvgrw, double *berr, int *n_err_bnds, double *err_bnds_norm,
              double *err_bnds_comp, int *nparams, double *params, double _Complex *work, double *rwork, int *info);
void sposvxx_(char *fact, char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, char *equed,
              float *s, float *b, int *ldb, float *x, int *ldx, float *rcond, float *rpvgrw, float *berr,
              int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *nparams, float *params, float *work,
              int *iwork, int *info);
void dposvxx_(char *fact, char *uplo, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, char *equed,
              double *s, double *b, int *ldb, double *x, int *ldx, double *rcond, double *rpvgrw, double *berr,
              int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp, int *nparams, double *params, double *work,
              int *iwork, int *info);
void cposvxx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf,
              char *equed, float *s, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond,
              float *rpvgrw, float *berr, int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *nparams,
              float *params, float _Complex *work, float *rwork, int *info);
void zposvxx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf,
              char *equed, double *s, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond,
              double *rpvgrw, double *berr, int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp, int *nparams,
              double *params, double _Complex *work, double *rwork, int *info);
void chesvxx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf,
              int *ipiv, char *equed, float *s, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond,
              float *rpvgrw, float *berr, int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *nparams,
              float *params, float _Complex *work, float *rwork, int *info);
void zhesvxx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf,
              int *ipiv, char *equed, double *s, double _Complex *b, int *ldb, double _Complex *x, int *ldx,
              double *rcond, double *rpvgrw, double *berr, int *n_err_bnds, double *err_bnds_norm,
              double *err_bnds_comp, int *nparams, double *params, double _Complex *work, double *rwork, int *info);

/**
 * Least Squares Solver family (16 operations)
 * GELS family: Overdetermined/Underdetermined Linear System
 * GELSY family: Complete Orthogonal Factorization
 * GELSS family: SVD-based Least Squares
 * GELSD family: Divide-and-Conquer SVD Least Squares
 */
void sgels_(const char *trans, int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, float *work,
            int *lwork, int *info);
void dgels_(const char *trans, int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, double *work,
            int *lwork, int *info);
void cgels_(const char *trans, int *m, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb,
            float _Complex *work, int *lwork, int *info);
void zgels_(const char *trans, int *m, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb,
            double _Complex *work, int *lwork, int *info);
void sgelss_(int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, float *s, float *rcond, int *rank,
             float *work, int *lwork, int *info);
void dgelss_(int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, double *s, double *rcond, int *rank,
             double *work, int *lwork, int *info);
void cgelss_(int *m, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, float *s,
             float *rcond, int *rank, float _Complex *work, int *lwork, float *rwork, int *info);
void zgelss_(int *m, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb, double *s,
             double *rcond, int *rank, double _Complex *work, int *lwork, double *rwork, int *info);
void sgelsd_(int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, float *s, float *rcond, int *rank,
             float *work, int *lwork, int *iwork, int *info);
void dgelsd_(int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, double *s, double *rcond, int *rank,
             double *work, int *lwork, int *iwork, int *info);
void cgelsd_(int *m, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, float *s,
             float *rcond, int *rank, float _Complex *work, int *lwork, float *rwork, int *iwork, int *info);
void zgelsd_(int *m, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb, double *s,
             double *rcond, int *rank, double _Complex *work, int *lwork, double *rwork, int *iwork, int *info);
void sgelsy_(int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, int *jpvt, float *rcond, int *rank,
             float *work, int *lwork, int *info);
void dgelsy_(int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, int *jpvt, double *rcond, int *rank,
             double *work, int *lwork, int *info);
void cgelsy_(int *m, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, int *jpvt,
             float *rcond, int *rank, float _Complex *work, int *lwork, float *rwork, int *info);
void zgelsy_(int *m, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb, int *jpvt,
             double *rcond, int *rank, double _Complex *work, int *lwork, double *rwork, int *info);

/**
 * Generalized Linear Least Squares (8 operations)
 * GGLSE family: Linear Equality-Constrained Least Squares
 * GGGLM family: Generalized Linear Model
 */
void sgglse_(int *m, int *n, int *p, float *a, int *lda, float *b, int *ldb, float *c__, float *d__, float *x,
             float *work, int *lwork, int *info);
void dgglse_(int *m, int *n, int *p, double *a, int *lda, double *b, int *ldb, double *c__, double *d__, double *x,
             double *work, int *lwork, int *info);
void cgglse_(int *m, int *n, int *p, float _Complex *a, int *lda, float _Complex *b, int *ldb, float _Complex *c__,
             float _Complex *d__, float _Complex *x, float _Complex *work, int *lwork, int *info);
void zgglse_(int *m, int *n, int *p, double _Complex *a, int *lda, double _Complex *b, int *ldb, double _Complex *c__,
             double _Complex *d__, double _Complex *x, double _Complex *work, int *lwork, int *info);
void sggglm_(int *n, int *m, int *p, float *a, int *lda, float *b, int *ldb, float *d__, float *x, float *y,
             float *work, int *lwork, int *info);
void dggglm_(int *n, int *m, int *p, double *a, int *lda, double *b, int *ldb, double *d__, double *x, double *y,
             double *work, int *lwork, int *info);
void cggglm_(int *n, int *m, int *p, float _Complex *a, int *lda, float _Complex *b, int *ldb, float _Complex *d__,
             float _Complex *x, float _Complex *y, float _Complex *work, int *lwork, int *info);
void zggglm_(int *n, int *m, int *p, double _Complex *a, int *lda, double _Complex *b, int *ldb, double _Complex *d__,
             double _Complex *x, double _Complex *y, double _Complex *work, int *lwork, int *info);

/**
 * Symmetric/Hermitian Eigenvalue Solver family (52 operations)
 * SYEV family: All eigenvalues and eigenvectors (dense)
 * SPEV family: Packed storage
 * SBEV family: Banded storage
 * STEV family: Tridiagonal storage
 * SYGV family: Generalized eigenvalue (dense)
 * SPGV family: Generalized eigenvalue (packed)
 * SBGV family: Generalized eigenvalue (banded)
 * CSYGV family: Generalized complex symmetric eigenvalue
 */
void ssyev_(char *jobz, char *uplo, int *n, float *a, int *lda, float *w, float *work, int *lwork, int *info);
void dsyev_(char *jobz, char *uplo, int *n, double *a, int *lda, double *w, double *work, int *lwork, int *info);
void cheev_(const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda, float *w, float _Complex *work,
            int *lwork, float *rwork, int *info);
void zheev_(const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda, double *w, double _Complex *work,
            int *lwork, double *rwork, int *info);
void ssyevd_(const char *jobz, const char *uplo, const int *n, float *a, const int *lda, float *w, float *work,
             const int *lwork, int *iwork, const int *liwork, int *info);
void dsyevd_(const char *jobz, const char *uplo, const int *n, double *a, const int *lda, double *w, double *work,
             const int *lwork, int *iwork, const int *liwork, int *info);
void cheevd_(const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda, float *w, float _Complex *work,
             int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);
void zheevd_(const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda, double *w, double _Complex *work,
             int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);
void ssyevx_(const char *jobz, const char *range, const char *uplo, const int *n, float *a, const int *lda,
             const float *vl, const float *vu, const int *il, const int *iu, const float *abstol, int *m, float *w,
             float *z, const int *ldz, float *work, const int *lwork, int *iwork, int *ifail, int *info);
void dsyevx_(const char *jobz, const char *range, const char *uplo, const int *n, double *a, const int *lda,
             const double *vl, const double *vu, const int *il, const int *iu, const double *abstol, int *m, double *w,
             double *z, const int *ldz, double *work, const int *lwork, int *iwork, int *ifail, int *info);
void cheevx_(const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a, int *lda, float *vl,
             float *vu, int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z, int *ldz,
             float _Complex *work, int *lwork, float *rwork, int *iwork, int *ifail, int *info);
void zheevx_(const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a, int *lda, double *vl,
             double *vu, int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z, int *ldz,
             double _Complex *work, int *lwork, double *rwork, int *iwork, int *ifail, int *info);
void ssyevr_(const char *jobz, const char *range, const char *uplo, const int *n, float *a, const int *lda,
             const float *vl, const float *vu, const int *il, const int *iu, const float *abstol, int *m, float *w,
             float *z, const int *ldz, int *isuppz, float *work, const int *lwork, int *iwork, const int *liwork,
             int *info);
void dsyevr_(const char *jobz, const char *range, const char *uplo, const int *n, double *a, const int *lda,
             const double *vl, const double *vu, const int *il, const int *iu, const double *abstol, int *m, double *w,
             double *z, const int *ldz, int *isuppz, double *work, const int *lwork, int *iwork, const int *liwork,
             int *info);
void cheevr_(char *jobz, char *range, char *uplo, int *n, float _Complex *a, int *lda, float *vl, float *vu, int *il,
             int *iu, float *abstol, int *m, float *w, float _Complex *z, int *ldz, int *isuppz, float _Complex *work,
             int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);
void zheevr_(char *jobz, char *range, char *uplo, int *n, double _Complex *a, int *lda, double *vl, double *vu, int *il,
             int *iu, double *abstol, int *m, double *w, double _Complex *z, int *ldz, int *isuppz,
             double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);
void sspev_(char *jobz, char *uplo, int *n, float *ap, float *w, float *z, int *ldz, float *work, int *info);
void dspev_(char *jobz, char *uplo, int *n, double *ap, double *w, double *z, int *ldz, double *work, int *info);
void chpev_(char *jobz, char *uplo, int *n, float _Complex *ap, float *w, float _Complex *z, int *ldz,
            float _Complex *work, float *rwork, int *info);
void zhpev_(char *jobz, char *uplo, int *n, double _Complex *ap, double *w, double _Complex *z, int *ldz,
            double _Complex *work, double *rwork, int *info);
void sspevd_(char *jobz, char *uplo, int *n, float *ap, float *w, float *z, int *ldz, float *work, int *lwork,
             int *iwork, int *liwork, int *info);
void dspevd_(char *jobz, char *uplo, int *n, double *ap, double *w, double *z, int *ldz, double *work, int *lwork,
             int *iwork, int *liwork, int *info);
void chpevd_(char *jobz, char *uplo, int *n, float _Complex *ap, float *w, float _Complex *z, int *ldz,
             float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);
void zhpevd_(char *jobz, char *uplo, int *n, double _Complex *ap, double *w, double _Complex *z, int *ldz,
             double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);
void sspevx_(char *jobz, char *range, char *uplo, int *n, float *ap, float *vl, float *vu, int *il, int *iu,
             float *abstol, int *m, float *w, float *z, int *ldz, float *work, int *iwork, int *ifail, int *info);
void dspevx_(char *jobz, char *range, char *uplo, int *n, double *ap, double *vl, double *vu, int *il, int *iu,
             double *abstol, int *m, double *w, double *z, int *ldz, double *work, int *iwork, int *ifail, int *info);
void chpevx_(char *jobz, char *range, char *uplo, int *n, float _Complex *ap, float *vl, float *vu, int *il, int *iu,
             float *abstol, int *m, float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork,
             int *iwork, int *ifail, int *info);
void zhpevx_(char *jobz, char *range, char *uplo, int *n, double _Complex *ap, double *vl, double *vu, int *il, int *iu,
             double *abstol, int *m, double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork,
             int *iwork, int *ifail, int *info);
void sstev_(const char *jobz, const int *n, float *d, float *e, float *z, const int *ldz, float *work, int *info);
void dstev_(const char *jobz, const int *n, double *d, double *e, double *z, const int *ldz, double *work, int *info);
void sstevd_(char *jobz, int *n, float *d, float *e, float *z, int *ldz, float *work, int *lwork, int *iwork,
             int *liwork, int *info);
void dstevd_(char *jobz, int *n, double *d, double *e, double *z, int *ldz, double *work, int *lwork, int *iwork,
             int *liwork, int *info);
void sstevr_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu, float *abstol,
             int *m, float *w, float *z, int *ldz, int *isuppz, float *work, int *lwork, int *iwork, int *liwork,
             int *info);
void dstevr_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu, int *il, int *iu,
             double *abstol, int *m, double *w, double *z, int *ldz, int *isuppz, double *work, int *lwork, int *iwork,
             int *liwork, int *info);
void sstevx_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu, float *abstol,
             int *m, float *w, float *z, int *ldz, float *work, int *iwork, int *info);
void dstevx_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu, int *il, int *iu,
             double *abstol, int *m, double *w, double *z, int *ldz, double *work, int *iwork, int *info);
void ssbev_(char *jobz, char *uplo, int *n, int *kd, float *ab, int *ldab, float *w, float *z, int *ldz, float *work,
            int *info);
void dsbev_(char *jobz, char *uplo, int *n, int *kd, double *ab, int *ldab, double *w, double *z, int *ldz,
            double *work, int *info);
void chbev_(char *jobz, char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, float *w, float _Complex *z,
            int *ldz, float _Complex *work, float *rwork, int *info);
void zhbev_(char *jobz, char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, double *w, double _Complex *z,
            int *ldz, double _Complex *work, double *rwork, int *info);
void ssbevd_(char *jobz, char *uplo, int *n, int *kd, float *ab, int *ldab, float *w, float *z, int *ldz, float *work,
             int *lwork, int *iwork, int *liwork, int *info);
void dsbevd_(char *jobz, char *uplo, int *n, int *kd, double *ab, int *ldab, double *w, double *z, int *ldz,
             double *work, int *lwork, int *iwork, int *liwork, int *info);
void chbevd_(char *jobz, char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, float *w, float _Complex *z,
             int *ldz, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);
void zhbevd_(char *jobz, char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, double *w, double _Complex *z,
             int *ldz, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork,
             int *info);
void ssbevx_(char *jobz, char *range, char *uplo, int *n, int *kd, float *ab, int *ldab, float *q, int *ldq, float *vl,
             float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z, int *ldz, float *work, int *iwork,
             int *ifail, int *info);
void dsbevx_(char *jobz, char *range, char *uplo, int *n, int *kd, double *ab, int *ldab, double *q, int *ldq,
             double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double *z, int *ldz,
             double *work, int *iwork, int *ifail, int *info);
void chbevx_(char *jobz, char *range, char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, float _Complex *q,
             int *ldq, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z,
             int *ldz, float _Complex *work, float *rwork, int *iwork, int *ifail, int *info);
void zhbevx_(char *jobz, char *range, char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, double _Complex *q,
             int *ldq, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z,
             int *ldz, double _Complex *work, double *rwork, int *iwork, int *ifail, int *info);
void ssygv_(int *itype, const char *jobz, const char *uplo, int *n, float *a, int *lda, float *b, int *ldb, float *w,
            float *work, int *lwork, int *info);
void dsygv_(int *itype, const char *jobz, const char *uplo, int *n, double *a, int *lda, double *b, int *ldb, double *w,
            double *work, int *lwork, int *info);
void csygv_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda, float _Complex *b,
            int *ldb, float *w, float _Complex *work, int *lwork, float *rwork, int *info);
void zsygv_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda, double _Complex *b,
            int *ldb, double *w, double _Complex *work, int *lwork, double *rwork, int *info);
void ssygvd_(int *itype, const char *jobz, const char *uplo, int *n, float *a, int *lda, float *b, int *ldb, float *w,
             float *work, int *lwork, int *iwork, int *liwork, int *info);
void dsygvd_(int *itype, const char *jobz, const char *uplo, int *n, double *a, int *lda, double *b, int *ldb,
             double *w, double *work, int *lwork, int *iwork, int *liwork, int *info);
void csygvd_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda, float _Complex *b,
             int *ldb, float *w, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork,
             int *info);
void zsygvd_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda, double _Complex *b,
             int *ldb, double *w, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork,
             int *liwork, int *info);
void ssygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float *a, int *lda, float *b,
             int *ldb, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z, int *ldz,
             float *work, int *lwork, int *iwork, int *ifail, int *info);
void dsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double *a, int *lda, double *b,
             int *ldb, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double *z, int *ldz,
             double *work, int *lwork, int *iwork, int *ifail, int *info);
void csygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a, int *lda,
             float _Complex *b, int *ldb, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w,
             float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork, int *iwork, int *ifail,
             int *info);
void zsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a, int *lda,
             double _Complex *b, int *ldb, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w,
             double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork, int *iwork, int *ifail,
             int *info);
void chegv_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda, float _Complex *b,
            int *ldb, float *w, float _Complex *work, int *lwork, float *rwork, int *info);
void zhegv_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda, double _Complex *b,
            int *ldb, double *w, double _Complex *work, int *lwork, double *rwork, int *info);
void chegvd_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda, float _Complex *b,
             int *ldb, float *w, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork,
             int *info);
void zhegvd_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda, double _Complex *b,
             int *ldb, double *w, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork,
             int *liwork, int *info);
void chegvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a, int *lda,
             float _Complex *b, int *ldb, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w,
             float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork, int *iwork, int *ifail,
             int *info);
void zhegvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a, int *lda,
             double _Complex *b, int *ldb, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w,
             double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork, int *iwork, int *ifail,
             int *info);
void sspgv_(int *itype, char *jobz, char *uplo, int *n, float *ap, float *bp, float *w, float *z, int *ldz, float *work,
            int *info);
void dspgv_(int *itype, char *jobz, char *uplo, int *n, double *ap, double *bp, double *w, double *z, int *ldz,
            double *work, int *info);
void chpgv_(int *itype, char *jobz, char *uplo, int *n, float _Complex *ap, float _Complex *bp, float *w,
            float _Complex *z, int *ldz, float _Complex *work, float *rwork, int *info);
void zhpgv_(int *itype, char *jobz, char *uplo, int *n, double _Complex *ap, double _Complex *bp, double *w,
            double _Complex *z, int *ldz, double _Complex *work, double *rwork, int *info);
void sspgvd_(int *itype, char *jobz, char *uplo, int *n, float *ap, float *bp, float *w, float *z, int *ldz,
             float *work, int *lwork, int *iwork, int *liwork, int *info);
void dspgvd_(int *itype, char *jobz, char *uplo, int *n, double *ap, double *bp, double *w, double *z, int *ldz,
             double *work, int *lwork, int *iwork, int *liwork, int *info);
void chpgvd_(int *itype, char *jobz, char *uplo, int *n, float _Complex *ap, float _Complex *bp, float *w,
             float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork,
             int *liwork, int *info);
void zhpgvd_(int *itype, char *jobz, char *uplo, int *n, double _Complex *ap, double _Complex *bp, double *w,
             double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork,
             int *liwork, int *info);
void sspgvx_(int *itype, char *jobz, char *range, char *uplo, int *n, float *ap, float *bp, float *vl, float *vu,
             int *il, int *iu, float *abstol, int *m, float *w, float *z, int *ldz, float *work, int *iwork, int *ifail,
             int *info);
void dspgvx_(int *itype, char *jobz, char *range, char *uplo, int *n, double *ap, double *bp, double *vl, double *vu,
             int *il, int *iu, double *abstol, int *m, double *w, double *z, int *ldz, double *work, int *iwork,
             int *ifail, int *info);
void chpgvx_(int *itype, char *jobz, char *range, char *uplo, int *n, float _Complex *ap, float _Complex *bp, float *vl,
             float *vu, int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z, int *ldz,
             float _Complex *work, float *rwork, int *iwork, int *ifail, int *info);
void zhpgvx_(int *itype, char *jobz, char *range, char *uplo, int *n, double _Complex *ap, double _Complex *bp,
             double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z, int *ldz,
             double _Complex *work, double *rwork, int *iwork, int *ifail, int *info);
void ssbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb, float *w,
            float *z, int *ldz, float *work, int *info);
void dsbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb, int *ldbb, double *w,
            double *z, int *ldz, double *work, int *info);
void chbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab, float _Complex *bb,
            int *ldbb, float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork, int *info);
void zhbgv_(char *jobz, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab, double _Complex *bb,
            int *ldbb, double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork, int *info);
void ssbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb, float *w,
             float *z, int *ldz, float *work, int *lwork, int *iwork, int *liwork, int *info);
void dsbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb, int *ldbb, double *w,
             double *z, int *ldz, double *work, int *lwork, int *iwork, int *liwork, int *info);
void chbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab, float _Complex *bb,
             int *ldbb, float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork,
             int *lrwork, int *iwork, int *liwork, int *info);
void zhbgvd_(char *jobz, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab, double _Complex *bb,
             int *ldbb, double *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork,
             int *lrwork, int *iwork, int *liwork, int *info);
void ssbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb,
             float *q, int *ldq, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z,
             int *ldz, float *work, int *iwork, int *ifail, int *info);
void dsbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb,
             int *ldbb, double *q, int *ldq, double *vl, double *vu, int *il, int *iu, double *abstol, int *m,
             double *w, double *z, int *ldz, double *work, int *iwork, int *ifail, int *info);
void chbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab,
             float _Complex *bb, int *ldbb, float _Complex *q, int *ldq, float *vl, float *vu, int *il, int *iu,
             float *abstol, int *m, float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork,
             int *iwork, int *ifail, int *info);
void zhbgvx_(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab,
             double _Complex *bb, int *ldbb, double _Complex *q, int *ldq, double *vl, double *vu, int *il, int *iu,
             double *abstol, int *m, double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork,
             int *iwork, int *ifail, int *info);

/**
 * Non-Symmetric Eigenvalue Solver family (16 operations)
 * GEES family: Schur factorization
 * GEEV family: Eigenvalues and eigenvectors
 */
typedef int (*sgees_sel_t)(const float *wr, const float *wi);
typedef int (*dgees_sel_t)(const double *wr, const double *wi);
typedef int (*cgees_sel_t)(float _Complex *w);
typedef int (*zgees_sel_t)(double _Complex *w);
typedef int (*sgeesx_sel_t)(float *wr, float *wi);
typedef int (*dgeesx_sel_t)(double *wr, double *wi);
typedef int (*cgeesx_sel_t)(const float _Complex *w);
typedef int (*zgeesx_sel_t)(const double _Complex *w);
void sgees_(char *jobvs, char *sort, sgees_sel_t select, int *n, float *a, int *lda, int *sdim, float *wr, float *wi,
            float *vs, int *ldvs, float *work, int *lwork, int *bwork, int *info);
void dgees_(char *jobvs, char *sort, dgees_sel_t select, int *n, double *a, int *lda, int *sdim, double *wr, double *wi,
            double *vs, int *ldvs, double *work, int *lwork, int *bwork, int *info);
void cgees_(char *jobvs, char *sort, cgees_sel_t select, int *n, float _Complex *a, int *lda, int *sdim,
            float _Complex *w, float _Complex *vs, int *ldvs, float _Complex *work, int *lwork, float *rwork,
            int *bwork, int *info);
void zgees_(char *jobvs, char *sort, zgees_sel_t select, int *n, double _Complex *a, int *lda, int *sdim,
            double _Complex *w, double _Complex *vs, int *ldvs, double _Complex *work, int *lwork, double *rwork,
            int *bwork, int *info);
void sgeesx_(char *jobvs, char *sort, sgeesx_sel_t select, char *sense, int *n, float *a, int *lda, int *sdim,
             float *wr, float *wi, float *vs, int *ldvs, float *rconde, float *rcondv, float *work, int *lwork,
             int *iwork, int *liwork, int *bwork, int *info);
void dgeesx_(char *jobvs, char *sort, dgeesx_sel_t select, char *sense, int *n, double *a, int *lda, int *sdim,
             double *wr, double *wi, double *vs, int *ldvs, double *rconde, double *rcondv, double *work, int *lwork,
             int *iwork, int *liwork, int *bwork, int *info);
void cgeesx_(char *jobvs, char *sort, cgeesx_sel_t select, char *sense, int *n, float _Complex *a, int *lda, int *sdim,
             float _Complex *w, float _Complex *vs, int *ldvs, float *rconde, float *rcondv, float _Complex *work,
             int *lwork, float *rwork, int *bwork, int *info);
void zgeesx_(char *jobvs, char *sort, zgeesx_sel_t select, char *sense, int *n, double _Complex *a, int *lda, int *sdim,
             double _Complex *w, double _Complex *vs, int *ldvs, double *rconde, double *rcondv, double _Complex *work,
             int *lwork, double *rwork, int *bwork, int *info);
void sgeev_(const char *jobvl, const char *jobvr, const int *n, float *a, const int *lda, float *wr, float *wi,
            float *vl, const int *ldvl, float *vr, const int *ldvr, float *work, const int *lwork, int *info);
void dgeev_(const char *jobvl, const char *jobvr, const int *n, double *a, const int *lda, double *wr, double *wi,
            double *vl, const int *ldvl, double *vr, const int *ldvr, double *work, const int *lwork, int *info);
void cgeev_(const char *jobvl, const char *jobvr, const int *n, float _Complex *a, const int *lda, float _Complex *w,
            float _Complex *vl, const int *ldvl, float _Complex *vr, const int *ldvr, float _Complex *work,
            const int *lwork, float *rwork, int *info);
void zgeev_(const char *jobvl, const char *jobvr, const int *n, double _Complex *a, const int *lda, double _Complex *w,
            double _Complex *vl, const int *ldvl, double _Complex *vr, const int *ldvr, double _Complex *work,
            const int *lwork, double *rwork, int *info);
void sgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, float *a, int *lda,
             float *wr, float *wi, float *vl, int *ldvl, float *vr, int *ldvr, int *ilo, int *ihi, float *scale,
             float *abnrm, float *rconde, float *rcondv, float *work, int *lwork, int *iwork, int *info);
void dgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, double *a, int *lda,
             double *wr, double *wi, double *vl, int *ldvl, double *vr, int *ldvr, int *ilo, int *ihi, double *scale,
             double *abnrm, double *rconde, double *rcondv, double *work, int *lwork, int *iwork, int *info);
void cgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, float _Complex *a,
             int *lda, float _Complex *w, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr, int *ilo,
             int *ihi, float *scale, float *abnrm, float *rconde, float *rcondv, float _Complex *work, int *lwork,
             float *rwork, int *info);
void zgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, double _Complex *a,
             int *lda, double _Complex *w, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr, int *ilo,
             int *ihi, double *scale, double *abnrm, double *rconde, double *rcondv, double _Complex *work, int *lwork,
             double *rwork, int *info);

/**
 * Singular Value Decomposition (8 operations)
 * GESVD family: Standard SVD
 * GESDD family: Divide-and-Conquer SVD
 */
void sgesvd_(const char *jobu, const char *jobvt, int *m, int *n, float *a, int *lda, float *s, float *u, int *ldu,
             float *vt, int *ldvt, float *work, int *lwork, int *info);
void dgesvd_(const char *jobu, const char *jobvt, int *m, int *n, double *a, int *lda, double *s, double *u, int *ldu,
             double *vt, int *ldvt, double *work, int *lwork, int *info);
void cgesvd_(const char *jobu, const char *jobvt, int *m, int *n, float _Complex *a, int *lda, float *s,
             float _Complex *u, int *ldu, float _Complex *vt, int *ldvt, float _Complex *work, int *lwork, float *rwork,
             int *info);
void zgesvd_(const char *jobu, const char *jobvt, int *m, int *n, double _Complex *a, int *lda, double *s,
             double _Complex *u, int *ldu, double _Complex *vt, int *ldvt, double _Complex *work, int *lwork,
             double *rwork, int *info);
void sgesdd_(const char *jobz, int *m, int *n, float *a, int *lda, float *s, float *u, int *ldu, float *vt, int *ldvt,
             float *work, int *lwork, int *iwork, int *info);
void dgesdd_(const char *jobz, int *m, int *n, double *a, int *lda, double *s, double *u, int *ldu, double *vt,
             int *ldvt, double *work, int *lwork, int *iwork, int *info);
void cgesdd_(const char *jobz, int *m, int *n, float _Complex *a, int *lda, float *s, float _Complex *u, int *ldu,
             float _Complex *vt, int *ldvt, float _Complex *work, int *lwork, float *rwork, int *iwork, int *info);
void zgesdd_(const char *jobz, int *m, int *n, double _Complex *a, int *lda, double *s, double _Complex *u, int *ldu,
             double _Complex *vt, int *ldvt, double _Complex *work, int *lwork, double *rwork, int *iwork, int *info);

/**
 * Generalized Eigenvalue Solver family (16 operations)
 * GGES family: Generalized Schur factorization
 * GGEV family: Generalized eigenvalues and eigenvectors
 */
typedef int (*sgges_sel_t)(float *alphar, float *alphai, float *beta);
typedef int (*dgges_sel_t)(double *alphar, double *alphai, double *beta);
typedef int (*cgges_sel_t)(float _Complex *alpha, float _Complex *beta);
typedef int (*zgges_sel_t)(double _Complex *alpha, double _Complex *beta);
typedef int (*sggesx_sel_t)(float *alphar, float *alphai, float *beta);
typedef int (*dggesx_sel_t)(double *alphar, double *alphai, double *beta);
typedef int (*cggesx_sel_t)(float _Complex *alpha, float _Complex *beta);
typedef int (*zggesx_sel_t)(double _Complex *alpha, double _Complex *beta);
void sgges_(char *jobvsl, char *jobvsr, char *sort, sgges_sel_t selctg, int *n, float *a, int *lda, float *b, int *ldb,
            int *sdim, float *alphar, float *alphai, float *beta, float *vsl, int *ldvsl, float *vsr, int *ldvsr,
            float *work, int *lwork, int *bwork, int *info);
void dgges_(char *jobvsl, char *jobvsr, char *sort, dgges_sel_t selctg, int *n, double *a, int *lda, double *b,
            int *ldb, int *sdim, double *alphar, double *alphai, double *beta, double *vsl, int *ldvsl, double *vsr,
            int *ldvsr, double *work, int *lwork, int *bwork, int *info);
void cgges_(char *jobvsl, char *jobvsr, char *sort, cgges_sel_t selctg, int *n, float _Complex *a, int *lda,
            float _Complex *b, int *ldb, int *sdim, float _Complex *alpha, float _Complex *beta, float _Complex *vsl,
            int *ldvsl, float _Complex *vsr, int *ldvsr, float _Complex *work, int *lwork, float *rwork, int *bwork,
            int *info);
void zgges_(char *jobvsl, char *jobvsr, char *sort, zgges_sel_t selctg, int *n, double _Complex *a, int *lda,
            double _Complex *b, int *ldb, int *sdim, double _Complex *alpha, double _Complex *beta,
            double _Complex *vsl, int *ldvsl, double _Complex *vsr, int *ldvsr, double _Complex *work, int *lwork,
            double *rwork, int *bwork, int *info);
void sggesx_(char *jobvsl, char *jobvsr, char *sort, sggesx_sel_t selctg, char *sense, int *n, float *a, int *lda,
             float *b, int *ldb, int *sdim, float *alphar, float *alphai, float *beta, float *vsl, int *ldvsl,
             float *vsr, int *ldvsr, float *rconde, float *rcondv, float *work, int *lwork, int *iwork, int *liwork,
             int *bwork, int *info);
void dggesx_(char *jobvsl, char *jobvsr, char *sort, dggesx_sel_t selctg, char *sense, int *n, double *a, int *lda,
             double *b, int *ldb, int *sdim, double *alphar, double *alphai, double *beta, double *vsl, int *ldvsl,
             double *vsr, int *ldvsr, double *rconde, double *rcondv, double *work, int *lwork, int *iwork, int *liwork,
             int *bwork, int *info);
void cggesx_(char *jobvsl, char *jobvsr, char *sort, cggesx_sel_t selctg, char *sense, int *n, float _Complex *a,
             int *lda, float _Complex *b, int *ldb, int *sdim, float _Complex *alpha, float _Complex *beta,
             float _Complex *vsl, int *ldvsl, float _Complex *vsr, int *ldvsr, float *rconde, float *rcondv,
             float _Complex *work, int *lwork, float *rwork, int *iwork, int *liwork, int *bwork, int *info);
void zggesx_(char *jobvsl, char *jobvsr, char *sort, zggesx_sel_t selctg, char *sense, int *n, double _Complex *a,
             int *lda, double _Complex *b, int *ldb, int *sdim, double _Complex *alpha, double _Complex *beta,
             double _Complex *vsl, int *ldvsl, double _Complex *vsr, int *ldvsr, double *rconde, double *rcondv,
             double _Complex *work, int *lwork, double *rwork, int *iwork, int *liwork, int *bwork, int *info);
void sggev_(const char *jobvl, const char *jobvr, const int *n, float *a, const int *lda, float *b, const int *ldb,
            float *alphar, float *alphai, float *beta, float *vl, const int *ldvl, float *vr, const int *ldvr,
            float *work, const int *lwork, int *info);
void dggev_(const char *jobvl, const char *jobvr, const int *n, double *a, const int *lda, double *b, const int *ldb,
            double *alphar, double *alphai, double *beta, double *vl, const int *ldvl, double *vr, const int *ldvr,
            double *work, const int *lwork, int *info);
void cggev_(const char *jobvl, const char *jobvr, int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb,
            float _Complex *alpha, float _Complex *beta, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
            float _Complex *work, int *lwork, float *rwork, int *info);
void zggev_(const char *jobvl, const char *jobvr, int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb,
            double _Complex *alpha, double _Complex *beta, double _Complex *vl, int *ldvl, double _Complex *vr,
            int *ldvr, double _Complex *work, int *lwork, double *rwork, int *info);
void sggevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, const int *n, float *a,
             const int *lda, float *b, const int *ldb, float *alphar, float *alphai, float *beta, float *vl,
             const int *ldvl, float *vr, const int *ldvr, int *ilo, int *ihi, float *lscale, float *rscale,
             float *abnrm, float *bbnrm, float *rconde, float *rcondv, float *work, const int *lwork, int *iwork,
             int *bwork, int *info);
void dggevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, const int *n, double *a,
             const int *lda, double *b, const int *ldb, double *alphar, double *alphai, double *beta, double *vl,
             const int *ldvl, double *vr, const int *ldvr, int *ilo, int *ihi, double *lscale, double *rscale,
             double *abnrm, double *bbnrm, double *rconde, double *rcondv, double *work, const int *lwork, int *iwork,
             int *bwork, int *info);
void cggevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, float _Complex *a,
             int *lda, float _Complex *b, int *ldb, float _Complex *alpha, float _Complex *beta, float _Complex *vl,
             int *ldvl, float _Complex *vr, int *ldvr, int *ilo, int *ihi, float *lscale, float *rscale, float *abnrm,
             float *bbnrm, float *rconde, float *rcondv, float _Complex *work, int *lwork, float *rwork, int *iwork,
             int *bwork, int *info);
void zggevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, double _Complex *a,
             int *lda, double _Complex *b, int *ldb, double _Complex *alpha, double _Complex *beta, double _Complex *vl,
             int *ldvl, double _Complex *vr, int *ldvr, int *ilo, int *ihi, double *lscale, double *rscale,
             double *abnrm, double *bbnrm, double *rconde, double *rcondv, double _Complex *work, int *lwork,
             double *rwork, int *iwork, int *bwork, int *info);

/**
 * Generalized SVD (8 operations)
 * GGSVD family: Legacy generalized SVD factorization
 * GGSVD3 family: Current generalized SVD factorization
 */
void sggsvd_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, float *a, int *lda, float *b,
             int *ldb, float *alpha, float *beta, float *u, int *ldu, float *v, int *ldv, float *q, int *ldq,
             float *work, int *iwork, int *info);
void dggsvd_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, double *a, int *lda, double *b,
             int *ldb, double *alpha, double *beta, double *u, int *ldu, double *v, int *ldv, double *q, int *ldq,
             double *work, int *iwork, int *info);
void cggsvd_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, float _Complex *a, int *lda,
             float _Complex *b, int *ldb, float *alpha, float *beta, float _Complex *u, int *ldu, float _Complex *v,
             int *ldv, float _Complex *q, int *ldq, float _Complex *work, int *lwork, float *rwork, int *iwork,
             int *info);
void zggsvd_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, double _Complex *a, int *lda,
             double _Complex *b, int *ldb, double *alpha, double *beta, double _Complex *u, int *ldu,
             double _Complex *v, int *ldv, double _Complex *q, int *ldq, double _Complex *work, int *lwork,
             double *rwork, int *iwork, int *info);
void sggsvd3_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, float *a, int *lda, float *b,
              int *ldb, float *alpha, float *beta, float *u, int *ldu, float *v, int *ldv, float *q, int *ldq,
              float *work, int *lwork, int *iwork, int *info);
void dggsvd3_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, double *a, int *lda,
              double *b, int *ldb, double *alpha, double *beta, double *u, int *ldu, double *v, int *ldv, double *q,
              int *ldq, double *work, int *lwork, int *iwork, int *info);
void cggsvd3_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, float _Complex *a, int *lda,
              float _Complex *b, int *ldb, float *alpha, float *beta, float _Complex *u, int *ldu, float _Complex *v,
              int *ldv, float _Complex *q, int *ldq, float _Complex *work, int *lwork, float *rwork, int *iwork,
              int *info);
void zggsvd3_(char *jobu, char *jobv, char *jobq, int *m, int *n, int *p, int *k, int *l, double _Complex *a, int *lda,
              double _Complex *b, int *ldb, double *alpha, double *beta, double _Complex *u, int *ldu,
              double _Complex *v, int *ldv, double _Complex *q, int *ldq, double _Complex *work, int *lwork,
              double *rwork, int *iwork, int *info);

/**
 * SVD Support/Decomposition (62 operations)
 * BDSDC family: Bidiagonal SVD via divide-and-conquer
 * BDSQR family: Bidiagonal QR iteration
 * BDQRI family: Bidiagonal QR iteration with singular vectors
 * LALS0/LALSA families: Least-squares updates in divide-and-conquer SVD
 * LALSD family: Least-squares solve using bidiagonal SVD
 * LASD family: Divide-and-conquer bidiagonal SVD stages
 * LASDQ family: Singular values of bidiagonal matrix
 * LASDT family: Divide-and-conquer computation tree setup
 * LASDX family: Secular equation update helper
 * LASQ family: Differential qd transforms for singular values
 * SYTD2/HETD2 families: Symmetric/Hermitian tridiagonal reduction
 */
FBR_EXPORT void sbdsdc_(char *uplo, char *compq, int *n, float *d, float *e, float *u, int *ldu, float *vt, int *ldvt,
                        float *q, int *iq, float *work, int *iwork, int *info);
FBR_EXPORT void dbdsdc_(char *uplo, char *compq, int *n, double *d, double *e, double *u, int *ldu, double *vt,
                        int *ldvt, double *q, int *iq, double *work, int *iwork, int *info);
void cbdsdc_(char *uplo, char *compq, int *n, float *d, float *e, float _Complex *u, int *ldu, float _Complex *vt,
             int *ldvt, float *q, int *iq, float *work, int *iwork, int *info);
void zbdsdc_(char *uplo, char *compq, int *n, double *d, double *e, double _Complex *u, int *ldu, double _Complex *vt,
             int *ldvt, double *q, int *iq, double *work, int *iwork, int *info);
void sbdsqr_(const char *uplo, const int *n, const int *ncvt, const int *nru, const int *ncc, float *d, float *e,
             float *vt, const int *ldvt, float *u, const int *ldu, float *c, const int *ldc, float *work, int *info);
void dbdsqr_(const char *uplo, const int *n, const int *ncvt, const int *nru, const int *ncc, double *d, double *e,
             double *vt, const int *ldvt, double *u, const int *ldu, double *c, const int *ldc, double *work,
             int *info);
void cbdsqr_(char *uplo, int *n, int *ncvt, int *nru, int *ncc, float *d, float *e, float _Complex *vt, int *ldvt,
             float _Complex *u, int *ldu, float _Complex *c, int *ldc, float *rwork, int *info);
void zbdsqr_(char *uplo, int *n, int *ncvt, int *nru, int *ncc, double *d, double *e, double _Complex *vt, int *ldvt,
             double _Complex *u, int *ldu, double _Complex *c, int *ldc, double *rwork, int *info);
void sbdqri_(int *n, float *d, float *e, float *u, int *ldu, float *v, int *ldv, float *work, int *info);
void dbdqri_(int *n, double *d, double *e, double *u, int *ldu, double *v, int *ldv, double *work, int *info);
void cbdqri_(int *n, float *d, float *e, float _Complex *u, int *ldu, float _Complex *v, int *ldv, float *work,
             int *info);
void zbdqri_(int *n, double *d, double *e, double _Complex *u, int *ldu, double _Complex *v, int *ldv, double *work,
             int *info);
void slals0_(int *icompq, int *nl, int *nr, int *sqre, int *nrhs, float *b, int *ldb, float *bx, int *ldbx, int *perm,
             int *givptr, int *givcol, int *ldgcol, float *givnum, int *ldgnum, float *poles, float *difl, float *difr,
             float *z, int *k, float *c, float *s, float *work, int *lwork, int *info);
void dlals0_(int *icompq, int *nl, int *nr, int *sqre, int *nrhs, double *b, int *ldb, double *bx, int *ldbx, int *perm,
             int *givptr, int *givcol, int *ldgcol, double *givnum, int *ldgnum, double *poles, double *difl,
             double *difr, double *z, int *k, double *c, double *s, double *work, int *lwork, int *info);
void slalsa_(int *icompq, int *smlsiz, int *n, int *nrhs, float *b, int *ldb, float *bx, int *ldbx, float *u, int *ldu,
             float *vt, int *ldvt, int *k, float *difl, float *difr, float *z, float *poles, int *givcol, int *ldgcol,
             int *perm, float *givnum, float *c, float *s, float *work, int *lwork, int *iwork, int *info);
void dlalsa_(int *icompq, int *smlsiz, int *n, int *nrhs, double *b, int *ldb, double *bx, int *ldbx, double *u,
             int *ldu, double *vt, int *ldvt, int *k, double *difl, double *difr, double *z, double *poles, int *givcol,
             int *ldgcol, int *perm, double *givnum, double *c, double *s, double *work, int *lwork, int *iwork,
             int *info);
void slalsd_(char *uplo, int *smlsiz, int *n, int *nrhs, float *d, float *e, float *b, int *ldb, float *rcond,
             int *rank, float *work, int *iwork, int *info);
void dlalsd_(char *uplo, int *smlsiz, int *n, int *nrhs, double *d, double *e, double *b, int *ldb, double *rcond,
             int *rank, double *work, int *iwork, int *info);
void slasd0_(const int *n, const int *sqre, float *d, const float *e, float *u, const int *ldu, float *vt,
             const int *ldvt, const int *smlsiz, int *iwork, float *work, int *info);
void dlasd0_(const int *n, const int *sqre, double *d, const double *e, double *u, const int *ldu, double *vt,
             const int *ldvt, const int *smlsiz, int *iwork, double *work, int *info);
void slasd1_(int *nl, int *nr, int *sqre, float *d, float *alpha, float *beta, float *u, int *ldu, float *vt, int *ldvt,
             int *idxq, int *iwork, float *work, int *info);
void dlasd1_(int *nl, int *nr, int *sqre, double *d, double *alpha, double *beta, double *u, int *ldu, double *vt,
             int *ldvt, int *idxq, int *iwork, double *work, int *info);
void slasd2_(const int *nl, const int *nr, const int *sqre, int *k, float *d, float *z, float *alpha, float *beta,
             float *u, const int *ldu, float *vt, const int *ldvt, float *dsigma, float *u2, const int *ldu2,
             float *vt2, const int *ldvt2, int *idxp, int *idx, int *idxc, int *idxq, int *coltyp, int *info);
void dlasd2_(const int *nl, const int *nr, const int *sqre, int *k, double *d, double *z, double *alpha, double *beta,
             double *u, const int *ldu, double *vt, const int *ldvt, double *dsigma, double *u2, const int *ldu2,
             double *vt2, const int *ldvt2, int *idxp, int *idx, int *idxc, int *idxq, int *coltyp, int *info);
void slasd3_(const int *nl, const int *nr, const int *sqre, const int *k, float *d, float *q, const int *ldq,
             float *dsigma, float *u, const int *ldu, float *u2, const int *ldu2, float *vt, const int *ldvt,
             float *vt2, const int *ldvt2, int *idxc, int *ctypes, float *z, int *info);
void dlasd3_(int *nl, int *nr, int *sqre, int *k, double *d, double *q, int *ldq, double *dsigma, double *u, int *ldu,
             double *u2, int *ldu2, double *vt, int *ldvt, double *vt2, int *ldvt2, int *idxc, int *ctot, double *z,
             int *info);
void slasd4_(int *n, float *d, float *z, float *delta, float *rho, float *sigma, float *work, int *info);
void dlasd4_(int *n, double *d, double *z, double *delta, double *rho, double *sigma, double *work, int *info);
void slasda_(int *icompq, int *smlsiz, int *n, int *sqre, float *d, float *e, float *u, int *ldu, float *vt, int *ldvt,
             int *k, float *difl, float *difr, float *z, float *zw, float *work, int *iwork, int *info);
void dlasda_(int *icompq, int *smlsiz, int *n, int *sqre, double *d, double *e, double *u, int *ldu, double *vt,
             int *ldvt, int *k, double *difl, double *difr, double *z, double *zw, double *work, int *iwork, int *info);
void slasd5_(int *i, float *d, float *z, float *delta, float *rho, float *dsigma, float *work);
void dlasd5_(int *i, double *d, double *z, double *delta, double *rho, double *dsigma, double *work);
void slasd6_(int *icompq, int *nl, int *nr, int *sqre, float *d, float *vf, float *vl, float *alpha, float *beta,
             int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, float *givnum, int *ldgnum, float *poles,
             float *difl, float *difr, float *z, int *k, float *c, float *s, float *work, int *iwork, int *info);
void dlasd6_(int *icompq, int *nl, int *nr, int *sqre, double *d, double *vf, double *vl, double *alpha, double *beta,
             int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, double *givnum, int *ldgnum, double *poles,
             double *difl, double *difr, double *z, int *k, double *c, double *s, double *work, int *iwork, int *info);
void slasd7_(int *icompq, int *nl, int *nr, int *sqre, int *k, float *d, float *z, float *zw, float *vf, float *vfw,
             float *vl, float *vlw, float *alpha, float *beta, float *dsigma, int *idx, int *idxp, int *idxq, int *perm,
             int *givptr, int *givcol, int *ldgcol, float *givnum, int *ldgnum, float *c, float *s, int *info);
void dlasd7_(int *icompq, int *nl, int *nr, int *sqre, int *k, double *d, double *z, double *zw, double *vf,
             double *vfw, double *vl, double *vlw, double *alpha, double *beta, double *dsigma, int *idx, int *idxp,
             int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, double *givnum, int *ldgnum, double *c,
             double *s, int *info);
void slasd8_(int *icompq, int *k, float *d, float *z, float *vf, float *vl, float *difl, float *difr, int *lddifr,
             float *dsigma, float *work, int *info);
void dlasd8_(int *icompq, int *k, double *d, double *z, double *vf, double *vl, double *difl, double *difr, int *lddifr,
             double *dsigma, double *work, int *info);
void slasdq_(const char *uplo, int *sqre, int *n, int *ncvt, int *nru, int *ncc, float *d, float *e, float *vt,
             int *ldvt, float *u, int *ldu, float *c, int *ldc, float *work, int *info);
void dlasdq_(const char *uplo, int *sqre, int *n, int *ncvt, int *nru, int *ncc, double *d, double *e, double *vt,
             int *ldvt, double *u, int *ldu, double *c, int *ldc, double *work, int *info);
void slasdt_(int *n, int *lvl, int *lnode, int *inode, int *ndiml, int *ndimr, int *msub);
void dlasdt_(int *n, int *lvl, int *lnode, int *inode, int *ndiml, int *ndimr, int *msub);
void slasdx_(int *icompq, int *nl, int *nr, int *sqre, float *d, float *z, float *deltak, float *delta, float *rho,
             int *nk, float *z2, float *work, int *info);
void dlasdx_(int *icompq, int *nl, int *nr, int *sqre, double *d, double *z, double *deltak, double *delta, double *rho,
             int *nk, double *z2, double *work, int *info);
void slasq1_(int *n, float *d, float *e, float *work, int *info);
void dlasq1_(int *n, double *d, double *e, double *work, int *info);
void slasq2_(int *n, float *z, int *info);
void dlasq2_(int *n, double *z, int *info);
void slasq3_(int *i0, int *n0, float *z, int *pp, float *dmin, float *sigma, float *desig, float *qmax, int *nfail,
             int *iter, int *ndiv, int *ieee, int *ttype, float *dmin1, float *dmin2, float *dn, float *dn1, float *dn2,
             float *g, float *tau);
void dlasq3_(int *i0, int *n0, double *z, int *pp, double *dmin, double *sigma, double *desig, double *qmax, int *nfail,
             int *iter, int *ndiv, int *ieee, int *ttype, double *dmin1, double *dmin2, double *dn, double *dn1,
             double *dn2, double *g, double *tau);
void slasq4_(int *i0, int *n0, float *z, int *pp, int *n0in, float *dmin, float *dmin1, float *dmin2, float *dn,
             float *dn1, float *dn2, float *tau, int *ttype, float *g);
void dlasq4_(int *i0, int *n0, double *z, int *pp, int *n0in, double *dmin, double *dmin1, double *dmin2, double *dn,
             double *dn1, double *dn2, double *tau, int *ttype, double *g);
void slasq5_(int *i0, int *n0, float *z, int *pp, float *tau, float *sigma, float *dmin, float *dmin1, float *dmin2,
             float *dn, float *dnm1, float *dnm2, int *ieee);
void dlasq5_(int *i0, int *n0, double *z, int *pp, double *tau, double *sigma, double *dmin, double *dmin1,
             double *dmin2, double *dn, double *dnm1, double *dnm2, int *ieee);
int slasq6_(int *i0, int *n0, float *z, int *pp);
int dlasq6_(int *i0, int *n0, double *z, int *pp);
void ssytd2_(char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, int *info);
void dsytd2_(char *uplo, int *n, double *a, int *lda, double *d, double *e, double *tau, int *info);
void shetd2_(char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, int *info);
void chetd2_(char *uplo, int *n, float _Complex *a, int *lda, float *d, float *e, float _Complex *tau, int *info);
void dhetd2_(char *uplo, int *n, double *a, int *lda, double *d, double *e, double *tau, int *info);
void zhetd2_(char *uplo, int *n, double _Complex *a, int *lda, double *d, double *e, double _Complex *tau, int *info);

#ifdef __cplusplus
}
#endif

#endif /* LAPACK_DRIVERS_REFERENCE_H */

