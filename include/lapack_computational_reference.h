/**
 * @file lapack_computational_reference.h
 * @brief LAPACK Computational Routines (Reference Implementation Headers)
 *
 * Computational routines implement the core factorization and
 * transformation algorithms used by LAPACK drivers:
 *
 * Categories:
 * - Matrix Factorizations: LU, Cholesky, QR, LQ, RQ, QL, RZ, Hessenberg, Bidiagonal
 * - Eigenvalue Reductions: Tridiagonal (symmetric), Hessenberg (general)
 * - QR Factorization: Householder reflectors and matrix generation
 * - SVD Reductions: Bidiagonal reduction for SVD
 * - Generalized Eigenvalue Reductions: To standard form
 * - Generalized Eigenvalue Algorithms: QZ algorithm, reordering
 * - Eigenvalue Computation: From reduced forms (tridiagonal, Hessenberg)
 *
 * Phase: Skeleton headers (will be populated with implementations)
 * Current: 871 operation forward declarations across 20+ factorization families
 */

#ifndef LAPACK_COMPUTATIONAL_REFERENCE_H
#define LAPACK_COMPUTATIONAL_REFERENCE_H

#include "fbr_export.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * Linear Equations - General Matrices (26 operations)
 * LU factorization and solvers
 */
FBR_EXPORT void sgeequ_(int *m, int *n, const float *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd,
                        float *amax, int *info);
FBR_EXPORT void dgeequ_(int *m, int *n, const double *a, int *lda, double *r, double *c, double *rowcnd, double *colcnd,
                        double *amax, int *info);
FBR_EXPORT void cgeequ_(int *m, int *n, const float _Complex *a, int *lda, float *r, float *c, float *rowcnd,
                        float *colcnd, float *amax, int *info);
FBR_EXPORT void zgeequ_(int *m, int *n, const double _Complex *a, int *lda, double *r, double *c, double *rowcnd,
                        double *colcnd, double *amax, int *info);
FBR_EXPORT void sgecon_(const char *norm, int *n, const float *a, int *lda, float *anorm, float *rcond, float *work,
                        int *iwork, int *info);
FBR_EXPORT void dgecon_(const char *norm, int *n, const double *a, int *lda, double *anorm, double *rcond, double *work,
                        int *iwork, int *info);
FBR_EXPORT void cgecon_(const char *norm, int *n, const float _Complex *a, int *lda, float *anorm, float *rcond,
                        float _Complex *work, float *rwork, int *info);
FBR_EXPORT void zgecon_(const char *norm, int *n, const double _Complex *a, int *lda, double *anorm, double *rcond,
                        double _Complex *work, double *rwork, int *info);
FBR_EXPORT void sgerfs_(const char *trans, const int *n, const int *nrhs, const float *a, const int *lda,
                        const float *af, const int *ldaf, const int *ipiv, const float *b, const int *ldb, float *x,
                        const int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
FBR_EXPORT void dgerfs_(const char *trans, const int *n, const int *nrhs, const double *a, const int *lda,
                        const double *af, const int *ldaf, const int *ipiv, const double *b, const int *ldb, double *x,
                        const int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);
FBR_EXPORT void cgerfs_(const char *trans, int *n, int *nrhs, const float _Complex *a, int *lda,
                        const float _Complex *af, int *ldaf, int *ipiv, const float _Complex *b, int *ldb,
                        float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork,
                        int *info);
FBR_EXPORT void zgerfs_(const char *trans, int *n, int *nrhs, const double _Complex *a, int *lda,
                        const double _Complex *af, int *ldaf, int *ipiv, const double _Complex *b, int *ldb,
                        double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork,
                        int *info);
FBR_EXPORT void sgerfsx_(char *trans, char *equed, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf,
                         int *ipiv, float *r, float *c, float *b, int *ldb, float *x, int *ldx, float *rcond,
                         float *berr, int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *nparams,
                         float *params, float *work, int *iwork, int *info);
FBR_EXPORT void dgerfsx_(char *trans, char *equed, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf,
                         int *ipiv, double *r, double *c, double *b, int *ldb, double *x, int *ldx, double *rcond,
                         double *berr, int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp, int *nparams,
                         double *params, double *work, int *iwork, int *info);
FBR_EXPORT void cgerfsx_(char *trans, char *equed, int *n, int *nrhs, float _Complex *a, int *lda,
                         float _Complex *af, int *ldaf, int *ipiv, float *r, float *c, float _Complex *b, int *ldb,
                         float _Complex *x, int *ldx, float *rcond, float *berr, int *n_err_bnds,
                         float *err_bnds_norm, float *err_bnds_comp, int *nparams, float *params,
                         float _Complex *work, float *rwork, int *info);
FBR_EXPORT void zgerfsx_(char *trans, char *equed, int *n, int *nrhs, double _Complex *a, int *lda,
                         double _Complex *af, int *ldaf, int *ipiv, double *r, double *c, double _Complex *b,
                         int *ldb, double _Complex *x, int *ldx, double *rcond, double *berr, int *n_err_bnds,
                         double *err_bnds_norm, double *err_bnds_comp, int *nparams, double *params,
                         double _Complex *work, double *rwork, int *info);
FBR_EXPORT void sgetri_(const int *n, float *A, const int *lda, const int *ipiv, float *work, const int *lwork,
                        int *info);
FBR_EXPORT void dgetri_(const int *n, double *A, const int *lda, const int *ipiv, double *work, const int *lwork,
                        int *info);
FBR_EXPORT void cgetri_(int *n, float _Complex *a, int *lda, const int *ipiv, float _Complex *work, int *lwork,
                        int *info);
FBR_EXPORT void zgetri_(int *n, double _Complex *a, int *lda, const int *ipiv, double _Complex *work, int *lwork,
                        int *info);
FBR_EXPORT void sgetrs_(const char *trans, const int *n, const int *nrhs, const float *a, const int *lda,
                        const int *ipiv, float *b, const int *ldb, int *info);
FBR_EXPORT void dgetrs_(const char *trans, const int *n, const int *nrhs, const double *a, const int *lda,
                        const int *ipiv, double *b, const int *ldb, int *info);
FBR_EXPORT void cgetrs_(const char *trans, int *n, int *nrhs, const float _Complex *a, int *lda, const int *ipiv,
                        float _Complex *b, int *ldb, int *info);
FBR_EXPORT void zgetrs_(const char *trans, int *n, int *nrhs, const double _Complex *a, int *lda, const int *ipiv,
                        double _Complex *b, int *ldb, int *info);
FBR_EXPORT void sgetrf_(int *m, int *n, float *A, int *lda, int *ipiv, int *info);
FBR_EXPORT void dgetrf_(int *m, int *n, double *A, int *lda, int *ipiv, int *info);
FBR_EXPORT void cgetrf_(int *m, int *n, float _Complex *a, int *lda, int *ipiv, int *info);
FBR_EXPORT void zgetrf_(int *m, int *n, double _Complex *a, int *lda, int *ipiv, int *info);
FBR_EXPORT void sgetf2_(const int *m, const int *n, float *A, const int *lda, float *work, const int *lwork, int *info);
FBR_EXPORT void dgetf2_(const int *m, const int *n, double *A, const int *lda, double *work, const int *lwork,
                        int *info);

/**
 * Linear Equations - General Banded (20 operations)
 * LU factorization for banded matrices
 */
FBR_EXPORT void sgbcon_(const char *norm, const int *n, const int *kl, const int *ku, const float *ab, const int *ldab,
                        const int *ipiv, const float *anorm, float *rcond, float *work, int *iwork, int *info);
FBR_EXPORT void dgbcon_(const char *norm, const int *n, const int *kl, const int *ku, const double *ab, const int *ldab,
                        const int *ipiv, const double *anorm, double *rcond, double *work, int *iwork, int *info);
FBR_EXPORT void cgbcon_(const char *norm, const int *n, const int *kl, const int *ku, const float _Complex *ab,
                        const int *ldab, const int *ipiv, const float *anorm, float *rcond, float _Complex *work,
                        int *iwork, int *info);
FBR_EXPORT void zgbcon_(const char *norm, const int *n, const int *kl, const int *ku, const double _Complex *ab,
                        const int *ldab, const int *ipiv, const double *anorm, double *rcond, double _Complex *work,
                        int *iwork, int *info);
FBR_EXPORT void sgbequ_(int *m, int *n, int *kl, int *ku, float *ab, int *ldab, float *r, float *c, float *rowcnd,
                        float *colcnd, float *amax, int *info);
FBR_EXPORT void dgbequ_(int *m, int *n, int *kl, int *ku, double *ab, int *ldab, double *r, double *c, double *rowcnd,
                        double *colcnd, double *amax, int *info);
FBR_EXPORT void cgbequ_(int *m, int *n, int *kl, int *ku, float _Complex *ab, int *ldab, float *r, float *c,
                        float *rowcnd, float *colcnd, float *amax, int *info);
FBR_EXPORT void zgbequ_(int *m, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, double *r, double *c,
                        double *rowcnd, double *colcnd, double *amax, int *info);
FBR_EXPORT void sgbrfs_(const char *trans, int *n, int *kl, int *ku, int *nrhs, float *ab, int *ldab, float *afb,
                        int *ldafb, int *ipiv, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr,
                        float *work, int *iwork, int *info);
FBR_EXPORT void dgbrfs_(const char *trans, int *n, int *kl, int *ku, int *nrhs, double *ab, int *ldab, double *afb,
                        int *ldafb, int *ipiv, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr,
                        double *work, int *iwork, int *info);
FBR_EXPORT void cgbrfs_(char *trans, int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *ldab,
                        float _Complex *afb, int *ldafb, int *ipiv, float _Complex *b, int *ldb, float _Complex *x,
                        int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
FBR_EXPORT void zgbrfs_(char *trans, int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *ldab,
                        double _Complex *afb, int *ldafb, int *ipiv, double _Complex *b, int *ldb, double _Complex *x,
                        int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
FBR_EXPORT void sgbtrf_(const int *m, const int *n, const int *kl, const int *ku, float *ab, const int *ldab, int *ipiv,
                        int *info);
FBR_EXPORT void dgbtrf_(const int *m, const int *n, const int *kl, const int *ku, double *ab, const int *ldab,
                        int *ipiv, int *info);
FBR_EXPORT void cgbtrf_(const int *m, const int *n, const int *kl, const int *ku, float _Complex *ab, const int *ldab,
                        int *ipiv, int *info);
FBR_EXPORT void zgbtrf_(const int *m, const int *n, const int *kl, const int *ku, double _Complex *ab, const int *ldab,
                        int *ipiv, int *info);
FBR_EXPORT void sgbtrs_(const char *trans, const int *n, const int *kl, const int *ku, const int *nrhs, const float *ab,
                        const int *ldab, const int *ipiv, float *b, const int *ldb, int *info);
FBR_EXPORT void dgbtrs_(const char *trans, const int *n, const int *kl, const int *ku, const int *nrhs,
                        const double *ab, const int *ldab, const int *ipiv, double *b, const int *ldb, int *info);
FBR_EXPORT void cgbtrs_(const char *trans, const int *n, const int *kl, const int *ku, const int *nrhs,
                        const float _Complex *ab, const int *ldab, const int *ipiv, float _Complex *b, const int *ldb,
                        int *info);
FBR_EXPORT void zgbtrs_(const char *trans, const int *n, const int *kl, const int *ku, const int *nrhs,
                        const double _Complex *ab, const int *ldab, const int *ipiv, double _Complex *b, const int *ldb,
                        int *info);

/**
 * Linear Equations - General Tridiagonal (16 operations)
 * LU factorization for tridiagonal matrices
 */
FBR_EXPORT void sgtcon_(const char *norm, const int *n, const float *dl, const float *d, const float *du,
                        const float *du2, const int *ipiv, const float *anorm, float *rcond, float *work, int *iwork,
                        int *info);
FBR_EXPORT void dgtcon_(const char *norm, const int *n, const double *dl, const double *d, const double *du,
                        const double *du2, const int *ipiv, const double *anorm, double *rcond, double *work,
                        int *iwork, int *info);
FBR_EXPORT void cgtcon_(const char *norm, const int *n, const float _Complex *dl, const float _Complex *d,
                        const float _Complex *du, const float _Complex *du2, const int *ipiv, const float *anorm,
                        float *rcond, float _Complex *work, int *info);
FBR_EXPORT void zgtcon_(const char *norm, const int *n, const double _Complex *dl, const double _Complex *d,
                        const double _Complex *du, const double _Complex *du2, const int *ipiv, const double *anorm,
                        double *rcond, double _Complex *work, int *info);
FBR_EXPORT void sgtrfs_(const char *trans, const int *n, const int *nrhs, const float *dl, const float *d,
                        const float *du, const float *dlf, const float *df, const float *duf, const float *du2,
                        const int *ipiv, const float *b, const int *ldb, float *x, const int *ldx, float *ferr,
                        float *berr, float *work, int *iwork, int *info);
FBR_EXPORT void dgtrfs_(const char *trans, const int *n, const int *nrhs, const double *dl, const double *d,
                        const double *du, const double *dlf, const double *df, const double *duf, const double *du2,
                        const int *ipiv, const double *b, const int *ldb, double *x, const int *ldx, double *ferr,
                        double *berr, double *work, int *iwork, int *info);
FBR_EXPORT void cgtrfs_(char *trans, int *n, int *nrhs, float _Complex *dl, float _Complex *d, float _Complex *du,
                        float _Complex *dlf, float _Complex *df, float _Complex *duf, float _Complex *du2, int *ipiv,
                        float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr,
                        float _Complex *work, float *rwork, int *info);
FBR_EXPORT void zgtrfs_(char *trans, int *n, int *nrhs, double _Complex *dl, double _Complex *d, double _Complex *du,
                        double _Complex *dlf, double _Complex *df, double _Complex *duf, double _Complex *du2,
                        int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr,
                        double *berr, double _Complex *work, double *rwork, int *info);
FBR_EXPORT void sgttrf_(const int *n, float *dl, float *d, float *du, float *du2, int *ipiv, int *info);
FBR_EXPORT void dgttrf_(const int *n, double *dl, double *d, double *du, double *du2, int *ipiv, int *info);
FBR_EXPORT void cgttrf_(int *n, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *du2,
                        int *ipiv, int *info);
FBR_EXPORT void zgttrf_(int *n, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *du2,
                        int *ipiv, int *info);
FBR_EXPORT void sgttrs_(const char *trans, const int *n, const int *nrhs, float *dl, float *d, float *du, float *du2,
                        const int *ipiv, float *b, const int *ldb, int *info);
FBR_EXPORT void dgttrs_(const char *trans, const int *n, const int *nrhs, double *dl, double *d, double *du,
                        double *du2, const int *ipiv, double *b, const int *ldb, int *info);
FBR_EXPORT void cgttrs_(const char *trans, const int *n, const int *nrhs, float _Complex *dl, float _Complex *d,
                        float _Complex *du, float _Complex *du2, const int *ipiv, float _Complex *b, const int *ldb,
                        int *info);
FBR_EXPORT void zgttrs_(const char *trans, const int *n, const int *nrhs, double _Complex *dl, double _Complex *d,
                        double _Complex *du, double _Complex *du2, const int *ipiv, double _Complex *b, const int *ldb,
                        int *info);

/**
 * Linear Equations - Positive Definite (24 operations)
 * Cholesky factorization and solvers
 */
FBR_EXPORT void spocon_(char *uplo, int *n, float *a, int *lda, float *anorm, float *rcond, float *work, int *iwork,
                        int *info);
FBR_EXPORT void dpocon_(char *uplo, int *n, double *a, int *lda, double *anorm, double *rcond, double *work, int *iwork,
                        int *info);
FBR_EXPORT void cpocon_(char *uplo, int *n, float _Complex *a, int *lda, float *anorm, float *rcond,
                        float _Complex *work, float *rwork, int *info);
FBR_EXPORT void zpocon_(char *uplo, int *n, double _Complex *a, int *lda, double *anorm, double *rcond,
                        double _Complex *work, double *rwork, int *info);
FBR_EXPORT void spoequ_(const int *n, const float *a, const int *lda, float *s, float *scond, float *amax, int *info);
FBR_EXPORT void dpoequ_(const int *n, const double *a, const int *lda, double *s, double *scond, double *amax,
                        int *info);
FBR_EXPORT void cpoequ_(const int *n, const float _Complex *a, const int *lda, float *s, float *scond, float *amax,
                        int *info);
FBR_EXPORT void zpoequ_(const int *n, const double _Complex *a, const int *lda, double *s, double *scond, double *amax,
                        int *info);
FBR_EXPORT void sporfs_(char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, float *b, int *ldb,
                        float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
FBR_EXPORT void dporfs_(char *uplo, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf, double *b, int *ldb,
                        double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);
FBR_EXPORT void cporfs_(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf,
                        float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr,
                        float _Complex *work, float *rwork, int *info);
FBR_EXPORT void zporfs_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf,
                        double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr,
                        double _Complex *work, double *rwork, int *info);
FBR_EXPORT void sporfsx_(char *uplo, char *equed, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf,
                         float *s, float *b, int *ldb, float *x, int *ldx, float *rcond, float *berr,
                         int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *n_params,
                         float *params, float *work, int *iwork, int *info);
FBR_EXPORT void dporfsx_(char *uplo, char *equed, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf,
                         double *s, double *b, int *ldb, double *x, int *ldx, double *rcond, double *berr,
                         int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp, int *nparams,
                         double *params, double *work, double *rwork, int *info);
FBR_EXPORT void cporfsx_(char *uplo, char *equed, int *n, int *nrhs, float _Complex *a, int *lda,
                         float _Complex *af, int *ldaf, float *s, float _Complex *b, int *ldb, float _Complex *x,
                         int *ldx, float *rcond, float *berr, int *n_err_bnds, float *err_bnds_norm,
                         float *err_bnds_comp, int *n_params, float *params, float _Complex *work, float *rwork,
                         int *info);
FBR_EXPORT void zporfsx_(char *uplo, char *equed, int *n, int *nrhs, double _Complex *a, int *lda,
                         double _Complex *af, int *ldaf, double *s, double _Complex *b, int *ldb,
                         double _Complex *x, int *ldx, double *rcond, double *berr, int *n_err_bnds,
                         double *err_bnds_norm, double *err_bnds_comp, int *n_params, double *params,
                         double _Complex *work, double *rwork, int *info);
FBR_EXPORT void spotrf_(char *uplo, int *n, float *a, int *lda, int *info);
FBR_EXPORT void dpotrf_(char *uplo, int *n, double *a, int *lda, int *info);
FBR_EXPORT void cpotrf_(const char *uplo, const int *n, float _Complex *a, const int *lda, int *info);
FBR_EXPORT void zpotrf_(const char *uplo, const int *n, double _Complex *a, const int *lda, int *info);
FBR_EXPORT void spotri_(const char *uplo, const int *n, float *a, const int *lda, int *info);
FBR_EXPORT void dpotri_(const char *uplo, const int *n, double *a, const int *lda, int *info);
FBR_EXPORT void cpotri_(const char *uplo, int *n, float _Complex *a, int *lda, int *info);
FBR_EXPORT void zpotri_(const char *uplo, int *n, double _Complex *a, int *lda, int *info);
FBR_EXPORT void spotrs_(const char *uplo, const int *n, const int *nrhs, const float *a, const int *lda, float *b,
                        const int *ldb, int *info);
FBR_EXPORT void dpotrs_(const char *uplo, const int *n, const int *nrhs, const double *a, const int *lda, double *b,
                        const int *ldb, int *info);
FBR_EXPORT void cpotrs_(const char *uplo, const int *n, const int *nrhs, const float _Complex *a, const int *lda,
                        float _Complex *b, const int *ldb, int *info);
FBR_EXPORT void zpotrs_(const char *uplo, const int *n, const int *nrhs, const double _Complex *a, const int *lda,
                        double _Complex *b, const int *ldb, int *info);

/**
 * Linear Equations - Positive Definite Packed (24 operations)
 * Cholesky factorization for packed storage
 */
FBR_EXPORT void sppcon_(const char *uplo, const int *n, const float *ap, const float *anorm, float *rcond, float *work,
                        int *iwork, int *info);
FBR_EXPORT void dppcon_(const char *uplo, const int *n, const double *ap, const double *anorm, double *rcond,
                        double *work, int *iwork, int *info);
FBR_EXPORT void cppcon_(char *uplo, int *n, float _Complex *ap, float *anorm, float *rcond, float _Complex *work,
                        float *rwork, int *info);
FBR_EXPORT void zppcon_(char *uplo, int *n, double _Complex *ap, double *anorm, double *rcond, double _Complex *work,
                        double *rwork, int *info);
FBR_EXPORT void sppequ_(const char *uplo, const int *n, const float *ap, float *s, float *scond, float *amax,
                        int *info);
FBR_EXPORT void dppequ_(const char *uplo, const int *n, const double *ap, double *s, double *scond, double *amax,
                        int *info);
FBR_EXPORT void cppequ_(const char *uplo, const int *n, const float _Complex *ap, float *s, float *scond, float *amax,
                        int *info);
FBR_EXPORT void zppequ_(const char *uplo, const int *n, const double _Complex *ap, double *s, double *scond,
                        double *amax, int *info);
FBR_EXPORT void spprfs_(char *uplo, int *n, int *nrhs, float *ap, float *afp, float *b, int *ldb, float *x, int *ldx,
                        float *ferr, float *berr, float *work, int *iwork, int *info);
FBR_EXPORT void dpprfs_(char *uplo, int *n, int *nrhs, double *ap, double *afp, double *b, int *ldb, double *x,
                        int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);
FBR_EXPORT void cpprfs_(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, float _Complex *b,
                        int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work,
                        float *rwork, int *info);
FBR_EXPORT void zpprfs_(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, double _Complex *b,
                        int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work,
                        double *rwork, int *info);
FBR_EXPORT void spptrf_(const char *uplo, const int *n, float *ap, int *info);
FBR_EXPORT void dpptrf_(const char *uplo, const int *n, double *ap, int *info);
FBR_EXPORT void cpptrf_(const char *uplo, const int *n, float _Complex *ap, int *info);
FBR_EXPORT void zpptrf_(const char *uplo, const int *n, double _Complex *ap, int *info);
FBR_EXPORT void spptri_(const char *uplo, const int *n, float *ap, int *info);
FBR_EXPORT void dpptri_(const char *uplo, const int *n, double *ap, int *info);
FBR_EXPORT void cpptri_(const char *uplo, const int *n, float _Complex *ap, int *info);
FBR_EXPORT void zpptri_(const char *uplo, const int *n, double _Complex *ap, int *info);
FBR_EXPORT void spptrs_(const char *uplo, const int *n, const int *nrhs, const float *ap, float *b, const int *ldb,
                        int *info);
FBR_EXPORT void dpptrs_(const char *uplo, const int *n, const int *nrhs, const double *ap, double *b, const int *ldb,
                        int *info);
FBR_EXPORT void cpptrs_(const char *uplo, const int *n, const int *nrhs, const float _Complex *ap, float _Complex *b,
                        const int *ldb, int *info);
FBR_EXPORT void zpptrs_(const char *uplo, const int *n, const int *nrhs, const double _Complex *ap, double _Complex *b,
                        const int *ldb, int *info);

/**
 * Linear Equations - Positive Definite Banded (20 operations)
 * Cholesky factorization for banded matrices
 */
FBR_EXPORT void spbcon_(const char *uplo, const int *n, const int *kd, const float *ab, const int *ldab,
                        const float *anorm, float *rcond, float *work, int *iwork, int *info);
FBR_EXPORT void dpbcon_(const char *uplo, const int *n, const int *kd, const double *ab, const int *ldab,
                        const double *anorm, double *rcond, double *work, int *iwork, int *info);
FBR_EXPORT void cpbcon_(const char *uplo, const int *n, const int *kd, const float _Complex *ab, const int *ldab,
                        const float *anorm, float *rcond, float _Complex *work, int *iwork, int *info);
FBR_EXPORT void zpbcon_(const char *uplo, const int *n, const int *kd, const double _Complex *ab, const int *ldab,
                        const double *anorm, double *rcond, double _Complex *work, int *iwork, int *info);
FBR_EXPORT void spbequ_(const char *uplo, const int *n, const int *kd, const float *ab, const int *ldab, float *s,
                        float *scond, float *amax, int *info);
FBR_EXPORT void dpbequ_(const char *uplo, const int *n, const int *kd, const double *ab, const int *ldab, double *s,
                        double *scond, double *amax, int *info);
FBR_EXPORT void cpbequ_(const char *uplo, const int *n, const int *kd, const float _Complex *ab, const int *ldab,
                        float *s, float *scond, float *amax, int *info);
FBR_EXPORT void zpbequ_(const char *uplo, const int *n, const int *kd, const double _Complex *ab, const int *ldab,
                        double *s, double *scond, double *amax, int *info);
FBR_EXPORT void spbrfs_(char *uplo, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb, float *b,
                        int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
FBR_EXPORT void dpbrfs_(char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *afb, int *ldafb,
                        double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork,
                        int *info);
FBR_EXPORT void cpbrfs_(char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *afb,
                        int *ldafb, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr,
                        float _Complex *work, float *rwork, int *info);
FBR_EXPORT void zpbrfs_(char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *afb,
                        int *ldafb, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr,
                        double *berr, double _Complex *work, double *rwork, int *info);
FBR_EXPORT void spbtrf_(const char *uplo, const int *n, const int *kd, float *ab, const int *ldab, int *info);
FBR_EXPORT void dpbtrf_(const char *uplo, const int *n, const int *kd, double *ab, const int *ldab, int *info);
FBR_EXPORT void cpbtrf_(const char *uplo, const int *n, const int *kd, float _Complex *ab, const int *ldab, int *info);
FBR_EXPORT void zpbtrf_(const char *uplo, const int *n, const int *kd, double _Complex *ab, const int *ldab, int *info);
FBR_EXPORT void spbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs, const float *ab,
                        const int *ldab, float *b, const int *ldb, int *info);
FBR_EXPORT void dpbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs, const double *ab,
                        const int *ldab, double *b, const int *ldb, int *info);
FBR_EXPORT void cpbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs, const float _Complex *ab,
                        const int *ldab, float _Complex *b, const int *ldb, int *info);
FBR_EXPORT void zpbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs, const double _Complex *ab,
                        const int *ldab, double _Complex *b, const int *ldb, int *info);

/**
 * Linear Equations - Positive Definite Tridiagonal (16 operations)
 * Cholesky factorization for tridiagonal matrices
 */
FBR_EXPORT void sptcon_(const int *n, const float *d, const float *e, const float *anorm, float *rcond, float *work,
                        int *info);
FBR_EXPORT void dptcon_(const int *n, const double *d, const double *e, const double *anorm, double *rcond,
                        double *work, int *info);
FBR_EXPORT void sptsv_(const int *n, const int *nrhs, float *d, float *e, float *b, const int *ldb, int *info);
FBR_EXPORT void dptsv_(const int *n, const int *nrhs, double *d, double *e, double *b, const int *ldb, int *info);
FBR_EXPORT void spttrf_(const int *n, float *d, float *e, int *info);
FBR_EXPORT void dpttrf_(const int *n, double *d, double *e, int *info);
FBR_EXPORT void spttrs_(const int *n, const int *nrhs, const float *d, const float *e, float *b, const int *ldb,
                        int *info);
FBR_EXPORT void dpttrs_(const int *n, const int *nrhs, const double *d, const double *e, double *b, const int *ldb,
                        int *info);

/**
 * Linear Equations - Symmetric/Hermitian Indefinite (40 operations)
 * Bunch-Kaufman factorization for indefinite symmetric/Hermitian
 */
FBR_EXPORT void ssytrf_(const char *uplo, const int *n, float *a, const int *lda, int *ipiv, float *work,
                        const int *lwork, int *info);
FBR_EXPORT void dsytrf_(const char *uplo, const int *n, double *a, const int *lda, int *ipiv, double *work,
                        const int *lwork, int *info);
FBR_EXPORT void csytrf_(char *uplo, int *n, float _Complex *a, int *lda, int *ipiv, float _Complex *work, int *lwork,
                        int *info);
FBR_EXPORT void zsytrf_(char *uplo, int *n, double _Complex *a, int *lda, int *ipiv, double _Complex *work, int *lwork,
                        int *info);
FBR_EXPORT void chetrf_(char *uplo, int *n, float _Complex *A, int *lda, int *ipiv, float _Complex *work, int *lwork,
                        int *info);
FBR_EXPORT void zhetrf_(char *uplo, int *n, double _Complex *A, int *lda, int *ipiv, double _Complex *work, int *lwork,
                        int *info);
FBR_EXPORT void ssytrs_(const char *uplo, const int *n, const int *nrhs, const float *a, const int *lda,
                        const int *ipiv, float *b, int *ldb, int *info);
FBR_EXPORT void dsytrs_(const char *uplo, const int *n, const int *nrhs, const double *a, const int *lda,
                        const int *ipiv, double *b, int *ldb, int *info);
FBR_EXPORT void csytrs_(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, int *ipiv, float _Complex *b,
                        int *ldb, int *info);
FBR_EXPORT void zsytrs_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv, double _Complex *b,
                        int *ldb, int *info);
FBR_EXPORT void chetrs_(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, int *ipiv, float _Complex *b,
                        int *ldb, int *info);
FBR_EXPORT void zhetrs_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv, double _Complex *b,
                        int *ldb, int *info);
FBR_EXPORT void ssytri_(const char *uplo, const int *n, float *a, const int *lda, const int *ipiv, float *work,
                        int *info);
FBR_EXPORT void dsytri_(const char *uplo, const int *n, double *a, const int *lda, const int *ipiv, double *work,
                        int *info);
FBR_EXPORT void csytri_(char *uplo, int *n, float _Complex *a, int *lda, const int *ipiv, float _Complex *work,
                        int *info);
FBR_EXPORT void zsytri_(char *uplo, int *n, double _Complex *a, int *lda, const int *ipiv, double _Complex *work,
                        int *info);
FBR_EXPORT void chetri_(char *uplo, int *n, float _Complex *a, int *lda, int *ipiv, float _Complex *work, int *info);
FBR_EXPORT void zhetri_(char *uplo, int *n, double _Complex *a, int *lda, const int *ipiv, double _Complex *work,
                        int *info);
FBR_EXPORT void ssycon_(char *uplo, int *n, float *a, int *lda, int *ipiv, float *anorm, float *rcond, float *work,
                        int *iwork, int *info);
FBR_EXPORT void dsycon_(char *uplo, int *n, double *a, int *lda, int *ipiv, double *anorm, double *rcond, double *work,
                        int *iwork, int *info);
FBR_EXPORT void csycon_(char *uplo, int *n, float _Complex *a, int *lda, int *ipiv, float *anorm, float *rcond,
                        float _Complex *work, int *info);
FBR_EXPORT void zsycon_(char *uplo, int *n, double _Complex *a, int *lda, int *ipiv, double *anorm, double *rcond,
                        double _Complex *work, int *info);
FBR_EXPORT void checon_(char *uplo, int *n, float _Complex *a, int *lda, int *ipiv, float *anorm, float *rcond,
                        float _Complex *work, int *info);
FBR_EXPORT void zhecon_(char *uplo, int *n, double _Complex *a, int *lda, int *ipiv, double *anorm, double *rcond,
                        double _Complex *work, int *info);
FBR_EXPORT void ssyrfs_(char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv, float *b,
                        int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
FBR_EXPORT void ssyrfsx_(char *uplo, char *equed, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf,
                         int *ipiv, float *s, float *b, int *ldb, float *x, int *ldx, float *rcond, float *berr,
                         int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp, int *nparams,
                         float *params, float *work, int *iwork, int *info);
FBR_EXPORT void sherfs_(const char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv,
                        float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *lwork,
                        int *iwork, int *info);
FBR_EXPORT void dsyrfs_(const char *uplo, const int *n, const int *nrhs, const double *a, const int *lda,
                        const double *af, const int *ldaf, const int *ipiv, const double *b, const int *ldb, double *x,
                        const int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);
FBR_EXPORT void dsyrfsx_(char *uplo, char *equed, int *n, int *nrhs, double *a, int *lda, double *af, int *ldaf,
                         int *ipiv, double *s, double *b, int *ldb, double *x, int *ldx, double *rcond,
                         double *berr, int *n_err_bnds, double *err_bnds_norm, double *err_bnds_comp,
                         int *n_params, double *params, double *work, int *iwork, int *info);
FBR_EXPORT void csyrfs_(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf,
                        int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr,
                        float _Complex *work, float *rwork, int *info);
FBR_EXPORT void csyrfsx_(char *uplo, char *equed, int *n, int *nrhs, float _Complex *a, int *lda,
                         float _Complex *af, int *ldaf, int *ipiv, float *s, float _Complex *b, int *ldb,
                         float _Complex *x, int *ldx, float *rcond, float *berr, int *n_err_bnds,
                         float *err_bnds_norm, float *err_bnds_comp, int *n_params, float *params,
                         float _Complex *work, float *rwork, int *info);
FBR_EXPORT void zsyrfs_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf,
                        int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr,
                        double *berr, double _Complex *work, double *rwork, int *info);
FBR_EXPORT void zsyrfsx_(char *uplo, char *equed, int *n, int *nrhs, double _Complex *a, int *lda,
                         double _Complex *af, int *ldaf, int *ipiv, double *s, double _Complex *b, int *ldb,
                         double _Complex *x, int *ldx, double *rcond, double *berr, int *n_err_bnds,
                         double *err_bnds_norm, double *err_bnds_comp, int *n_params, double *params,
                         double _Complex *work, double *rwork, int *info);
FBR_EXPORT void cherfs_(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf,
                        int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr,
                        float _Complex *work, float *rwork, int *info);
FBR_EXPORT void zherfs_(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf,
                        int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr,
                        double *berr, double _Complex *work, double *rwork, int *info);
FBR_EXPORT void cherfsx_(char *uplo, char *equed, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af,
                         int *ldaf, int *ipiv, float *s, float _Complex *b, int *ldb, float _Complex *x, int *ldx,
                         float *rcond, float *berr, int *n_err_bnds, float *err_bnds_norm, float *err_bnds_comp,
                         int *nparams, float *params, float _Complex *work, float *rwork, int *info);
FBR_EXPORT void zherfsx_(char *uplo, char *equed, int *n, int *nrhs, double _Complex *a, int *lda,
                         double _Complex *af, int *ldaf, int *ipiv, double *s, double _Complex *b, int *ldb,
                         double _Complex *x, int *ldx, double *rcond, double *berr, int *n_err_bnds,
                         double *err_bnds_norm, double *err_bnds_comp, int *nparams, double *params,
                         double _Complex *work, double *rwork, int *info);
FBR_EXPORT void ssytrf_aa_(const char *uplo, const int *n, float *a, const int *lda, int *ipiv, float *work,
                           const int *lwork, int *info);
FBR_EXPORT void ssytrf_rook_(const char *uplo, const int *n, float *a, const int *lda, int *ipiv, float *work,
                             const int *lwork, int *info);
FBR_EXPORT void dsytrf_rook_(const char *uplo, const int *n, double *a, const int *lda, int *ipiv, double *work,
                             const int *lwork, int *info);
FBR_EXPORT void csytrf_rook_(const char *uplo, const int *n, float _Complex *a, const int *lda, int *ipiv,
                             float _Complex *work, const int *lwork, int *info);
FBR_EXPORT void zsytrf_rook_(const char *uplo, const int *n, double _Complex *a, const int *lda, int *ipiv,
                             double _Complex *work, const int *lwork, int *info);
FBR_EXPORT void chetrf_rook_(const char *uplo, const int *n, float _Complex *a, const int *lda, int *ipiv,
                             float _Complex *work, const int *lwork, int *info);
FBR_EXPORT void zhetrf_rook_(const char *uplo, const int *n, double _Complex *a, const int *lda, int *ipiv,
                             double _Complex *work, const int *lwork, int *info);
FBR_EXPORT void ssytri2_(char *uplo, int *n, float *a, int *lda, int *ipiv, float *work, int *lwork, int *info);
FBR_EXPORT void dsytri2_(char *uplo, int *n, double *a, int *lda, int *ipiv, double *work, int *lwork, int *info);
FBR_EXPORT void csytri2_(char *uplo, int *n, float _Complex *a, int *lda, const int *ipiv, float _Complex *work,
                         int *lwork, int *info);

/**
 * Linear Equations - Symmetric/Hermitian Indefinite Packed (37 operations)
 * Bunch-Kaufman for packed indefinite symmetric/Hermitian
 */
FBR_EXPORT void sspcon_(char *uplo, int *n, const float *ap, const int *ipiv, float *anorm, float *rcond, float *work,
                        int *iwork, int *info);
FBR_EXPORT void dspcon_(char *uplo, int *n, const double *ap, const int *ipiv, double *anorm, double *rcond,
                        double *work, int *iwork, int *info);
FBR_EXPORT void cspcon_(char *uplo, int *n, float _Complex *ap, int *ipiv, float *anorm, float *rcond,
                        float _Complex *work, int *info);
FBR_EXPORT void zspcon_(char *uplo, int *n, double _Complex *ap, int *ipiv, double *anorm, double *rcond,
                        double _Complex *work, int *info);
FBR_EXPORT void chpcon_(char *uplo, int *n, float _Complex *ap, int *ipiv, float *anorm, float *rcond,
                        float _Complex *work, float *rwork, int *info);
FBR_EXPORT void zhpcon_(char *uplo, int *n, double _Complex *ap, int *ipiv, double *anorm, double *rcond,
                        double _Complex *work, double *rwork, int *info);
FBR_EXPORT void ssprfs_(char *uplo, int *n, int *nrhs, float *ap, float *afp, int *ipiv, float *b, int *ldb, float *x,
                        int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
FBR_EXPORT void dsprfs_(const char *uplo, const int *n, const int *nrhs, const double *ap, const double *afp,
                        const int *ipiv, const double *b, const int *ldb, double *x, const int *ldx, double *ferr,
                        double *berr, double *work, int *iwork, int *info);
FBR_EXPORT void shprfs_(const char *uplo, int *n, int *nrhs, float *ap, float *afp, int *ipiv, float *b, int *ldb,
                        float *x, int *ldx, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *info);
FBR_EXPORT void csprfs_(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, int *ipiv,
                        float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr,
                        float _Complex *work, float *rwork, int *info);
FBR_EXPORT void zsprfs_(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, int *ipiv,
                        double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr,
                        double _Complex *work, double *rwork, int *info);
FBR_EXPORT void chprfs_(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, int *ipiv,
                        float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr,
                        float _Complex *work, float *rwork, int *info);
FBR_EXPORT void zhprfs_(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, int *ipiv,
                        double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr,
                        double _Complex *work, double *rwork, int *info);
FBR_EXPORT void ssptrf_(const char *uplo, const int *n, float *ap, int *ipiv, int *info);
FBR_EXPORT void dsptrf_(const char *uplo, const int *n, double *ap, int *ipiv, int *info);
FBR_EXPORT void csptrf_(char *uplo, int *n, float _Complex *ap, int *ipiv, int *info);
FBR_EXPORT void zsptrf_(char *uplo, int *n, double _Complex *ap, int *ipiv, int *info);
FBR_EXPORT void chptrf_(char *uplo, int *n, float _Complex *ap, int *ipiv, int *info);
FBR_EXPORT void zhptrf_(char *uplo, int *n, double _Complex *ap, int *ipiv, int *info);
FBR_EXPORT void ssptri_(const char *uplo, const int *n, float *ap, const int *ipiv, float *work, int *info);
FBR_EXPORT void dsptri_(const char *uplo, const int *n, double *ap, const int *ipiv, double *work, int *info);
FBR_EXPORT void csptri_(char *uplo, int *n, float _Complex *ap, int *ipiv, float _Complex *work, int *info);
FBR_EXPORT void zsptri_(char *uplo, int *n, double _Complex *ap, int *ipiv, double _Complex *work, int *info);
FBR_EXPORT void chptri_(char *uplo, int *n, float _Complex *ap, int *ipiv, float _Complex *work, int *info);
FBR_EXPORT void zhptri_(char *uplo, int *n, double _Complex *ap, int *ipiv, double _Complex *work, int *info);
FBR_EXPORT void ssptrs_(char *uplo, int *n, int *nrhs, float *ap, int *ipiv, float *b, int *ldb, int *info);
FBR_EXPORT void dsptrs_(char *uplo, int *n, int *nrhs, double *ap, int *ipiv, double *b, int *ldb, int *info);
FBR_EXPORT void csptrs_(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb,
                        int *info);
FBR_EXPORT void zsptrs_(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb,
                        int *info);
FBR_EXPORT void chptrs_(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb,
                        int *info);
FBR_EXPORT void zhptrs_(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb,
                        int *info);

/**
 * Linear Equations - Symmetric/Hermitian Indefinite Banded (4 operations)
 * Bunch-Kaufman for banded indefinite
 */
FBR_EXPORT void ssbtrf_(char *uplo, int *n, int *kd, float *ab, int *ldab, int *info);
FBR_EXPORT void dsbtrf_(char *uplo, int *n, int *kd, double *ab, int *ldab, int *info);
FBR_EXPORT void chbtrf_(char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, int *info);
FBR_EXPORT void zhbtrf_(char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, int *info);

/**
 * Linear Equations - Triangular (16 operations)
 * Inversion and solving for triangular systems
 */
FBR_EXPORT void strtri_(const char *uplo, const char *diag, const int *n, float *A, const int *lda, int *info);
FBR_EXPORT void dtrtri_(const char *uplo, const char *diag, const int *n, double *A, const int *lda, int *info);
FBR_EXPORT void ctrtri_(const char *uplo, const char *diag, int *n, float _Complex *a, int *lda, int *info);
FBR_EXPORT void ztrtri_(const char *uplo, const char *diag, int *n, double _Complex *a, int *lda, int *info);
FBR_EXPORT void strtrs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const float *A,
                        int *lda, float *B, int *ldb, int *info);
FBR_EXPORT void dtrtrs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const double *A,
                        int *lda, double *B, int *ldb, int *info);
FBR_EXPORT void ctrtrs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs,
                        const float _Complex *a, int *lda, float _Complex *b, int *ldb, int *info);
FBR_EXPORT void ztrtrs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs,
                        const double _Complex *a, int *lda, double _Complex *b, int *ldb, int *info);
FBR_EXPORT void strcon_(const char *norm_ch, const char *uplo, const char *diag, int *n, const float *a, int *lda,
                        float *rcond, float *work, int *iwork, int *info);
FBR_EXPORT void dtrcon_(const char *norm_ch, const char *uplo, const char *diag, int *n, const double *a, int *lda,
                        double *rcond, double *work, int *iwork, int *info);
FBR_EXPORT void ctrcon_(const char *norm_ch, const char *uplo, const char *diag, int *n, const float _Complex *a,
                        int *lda, float *rcond, float _Complex *work, float *rwork, int *info);
FBR_EXPORT void ztrcon_(const char *norm_ch, const char *uplo, const char *diag, int *n, const double _Complex *a,
                        int *lda, double *rcond, double _Complex *work, double *rwork, int *info);
FBR_EXPORT void strrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const float *a,
                        int *lda, const float *b, int *ldb, const float *x, int *ldx, float *ferr, float *berr,
                        float *work, int *iwork, int *info);
FBR_EXPORT void dtrrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const double *a,
                        int *lda, const double *b, int *ldb, const double *x, int *ldx, double *ferr, double *berr,
                        double *work, int *iwork, int *info);
FBR_EXPORT void ctrrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs,
                        const float _Complex *a, int *lda, const float _Complex *b, int *ldb, const float _Complex *x,
                        int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
FBR_EXPORT void ztrrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs,
                        const double _Complex *a, int *lda, const double _Complex *b, int *ldb,
                        const double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work,
                        double *rwork, int *info);

/**
 * Linear Equations - Triangular Packed (16 operations)
 * Packed storage triangular operations
 */
FBR_EXPORT void stptri_(const char *uplo, const char *diag, const int *n, float *ap, int *info);
FBR_EXPORT void dtptri_(const char *uplo, const char *diag, const int *n, double *ap, int *info);
FBR_EXPORT void ctptri_(const char *uplo, const char *diag, const int *n, float _Complex *ap, int *info);
FBR_EXPORT void ztptri_(const char *uplo, const char *diag, const int *n, double _Complex *ap, int *info);
FBR_EXPORT void stptrs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, float *ap, float *b, int *ldb,
                        int *info);
FBR_EXPORT void dtptrs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, double *ap, double *b, int *ldb,
                        int *info);
FBR_EXPORT void ctptrs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, float _Complex *ap, float _Complex *b,
                        int *ldb, int *info);
FBR_EXPORT void ztptrs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, double _Complex *ap, double _Complex *b,
                        int *ldb, int *info);
FBR_EXPORT void stpcon_(char *norm_ch, char *uplo, char *diag, int *n, float *ap, float *rcond, float *work, int *iwork,
                        int *info);
FBR_EXPORT void dtpcon_(char *norm_ch, char *uplo, char *diag, int *n, double *ap, double *rcond, double *work,
                        int *iwork, int *info);
FBR_EXPORT void ctpcon_(char *norm, char *uplo, char *diag, int *n, float _Complex *ap, float *rcond,
                        float _Complex *work, float *rwork, int *info);
FBR_EXPORT void ztpcon_(char *norm, char *uplo, char *diag, int *n, double _Complex *ap, double *rcond,
                        double _Complex *work, double *rwork, int *info);
FBR_EXPORT void stprfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, float *ap, float *b,
                        int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
FBR_EXPORT void dtprfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, double *ap, double *b,
                        int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);
FBR_EXPORT void ctprfs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, float _Complex *ap, float _Complex *b,
                        int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work,
                        float *rwork, int *info);
FBR_EXPORT void ztprfs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, double _Complex *ap, double _Complex *b,
                        int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work,
                        double *rwork, int *info);

/**
 * Linear Equations - Triangular Banded (12 operations)
 * Banded storage triangular operations
 */
FBR_EXPORT void stbcon_(char *norm_ch, char *uplo, char *diag, int *n, int *kd, float *ab, int *ldab, float *rcond,
                        float *work, int *iwork, int *info);
FBR_EXPORT void dtbcon_(char *norm_ch, char *uplo, char *diag, int *n, int *kd, double *ab, int *ldab, double *rcond,
                        double *work, int *iwork, int *info);
FBR_EXPORT void ctbcon_(char *norm, char *uplo, char *diag, int *n, int *kd, float _Complex *ab, int *ldab,
                        float *rcond, float _Complex *work, float *rwork, int *info);
FBR_EXPORT void ztbcon_(char *norm, char *uplo, char *diag, int *n, int *kd, double _Complex *ab, int *ldab,
                        double *rcond, double _Complex *work, double *rwork, int *info);
FBR_EXPORT void stbrfs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *b,
                        int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
FBR_EXPORT void dtbrfs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, double *ab, int *ldab,
                        double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork,
                        int *info);
FBR_EXPORT void ctbrfs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab,
                        float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr,
                        float _Complex *work, float *rwork, int *info);
FBR_EXPORT void ztbrfs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab,
                        double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr,
                        double _Complex *work, double *rwork, int *info);
FBR_EXPORT void stbtrs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *b,
                        int *ldb, int *info);
FBR_EXPORT void dtbtrs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, double *ab, int *ldab,
                        double *b, int *ldb, int *info);
FBR_EXPORT void ctbtrs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab,
                        float _Complex *b, int *ldb, int *info);
FBR_EXPORT void ztbtrs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab,
                        double _Complex *b, int *ldb, int *info);

/**
 * QR Factorization (20 operations)
 * Householder reflector-based QR decomposition
 */
FBR_EXPORT void sgeqf2_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *info);
FBR_EXPORT void dgeqf2_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *info);
FBR_EXPORT void sgeqr2_(const int *m, const int *n, float *A, const int *lda, float *tau, float *work, int *info);
FBR_EXPORT void dgeqr2_(const int *m, const int *n, double *A, const int *lda, double *tau, double *work, int *info);
FBR_EXPORT void sgeqrf_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void dgeqrf_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
FBR_EXPORT void cgeqrf_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work,
                        int *lwork, int *info);
FBR_EXPORT void zgeqrf_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work,
                        int *lwork, int *info);
FBR_EXPORT void sgeqp3_(const int *m, const int *n, float *A, const int *lda, int *jpvt, float *tau, float *work,
                        const int *lwork, int *info);
FBR_EXPORT void dgeqp3_(const int *m, const int *n, double *A, const int *lda, int *jpvt, double *tau, double *work,
                        const int *lwork, int *info);
FBR_EXPORT void cgeqp3_(int *m, int *n, float _Complex *A, int *lda, int *jpvt, float _Complex *tau,
                        float _Complex *work, int *lwork, float *rwork, int *info);
FBR_EXPORT void zgeqp3_(int *m, int *n, double _Complex *A, int *lda, int *jpvt, double _Complex *tau,
                        double _Complex *work, int *lwork, double *rwork, int *info);
FBR_EXPORT void sgeqpf_(const int *m, const int *n, float *a, const int *lda, int *jpvt, float *tau, float *work,
                        int *info);
FBR_EXPORT void dgeqpf_(const int *m, const int *n, double *a, const int *lda, int *jpvt, double *tau, double *work,
                        int *info);
FBR_EXPORT void cgeqpf_(int *m, int *n, float _Complex *A, int *lda, int *jpvt, float _Complex *tau,
                        float _Complex *work, float *rwork, int *info);
FBR_EXPORT void zgeqpf_(int *m, int *n, double _Complex *A, int *lda, int *jpvt, double _Complex *tau,
                        double _Complex *work, double *rwork, int *info);
FBR_EXPORT void sorgqr_(const int *m, const int *n, const int *k, float *A, const int *lda, const float *tau,
                        float *work, const int *lwork, int *info);
FBR_EXPORT void dorgqr_(const int *m, const int *n, const int *k, double *A, const int *lda, const double *tau,
                        double *work, const int *lwork, int *info);
FBR_EXPORT void cungqr_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau,
                        float _Complex *work, int *lwork, int *info);
FBR_EXPORT void zungqr_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau,
                        double _Complex *work, int *lwork, int *info);
FBR_EXPORT void slasr_(const char *side, const char *pivot, const char *direct, const int *m, const int *n,
                       const float *c, const float *s, float *a, const int *lda);
FBR_EXPORT void dlasr_(const char *side, const char *pivot, const char *direct, const int *m, const int *n,
                       const double *c, const double *s, double *a, const int *lda);

/**
 * Expert Schur and Eigenvalue Drivers (5 operations)
 * Real-valued expert routines with workspace-query support and simplified
 * reference fallbacks for 1x1 and small diagnostic cases.
 */
typedef int (*sgeesx_sel_t)(float *wr, float *wi);
typedef int (*dgeesx_sel_t)(double *wr, double *wi);
FBR_EXPORT void sgeesx_(char *jobvs, char *sort, sgeesx_sel_t select, char *sense, int *n, float *a, int *lda,
                        int *sdim, float *wr, float *wi, float *vs, int *ldvs, float *rconde, float *rcondv,
                        float *work, int *lwork, int *iwork, int *liwork, int *bwork, int *info);
FBR_EXPORT void dgeesx_(char *jobvs, char *sort, dgeesx_sel_t select, char *sense, int *n, double *a, int *lda,
                        int *sdim, double *wr, double *wi, double *vs, int *ldvs, double *rconde, double *rcondv,
                        double *work, int *lwork, int *iwork, int *liwork, int *bwork, int *info);
FBR_EXPORT void sgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, float *a,
                        int *lda, float *wr, float *wi, float *vl, int *ldvl, float *vr, int *ldvr, int *ilo, int *ihi,
                        float *scale, float *abnrm, float *rconde, float *rcondv, float *work, int *lwork, int *iwork,
                        int *info);
FBR_EXPORT void dgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, double *a,
                        int *lda, double *wr, double *wi, double *vl, int *ldvl, double *vr, int *ldvr, int *ilo,
                        int *ihi, double *scale, double *abnrm, double *rconde, double *rcondv, double *work,
                        int *lwork, int *iwork, int *info);
FBR_EXPORT void cgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n,
                        float _Complex *a, int *lda, float _Complex *w, float _Complex *vl, int *ldvl,
                        float _Complex *vr, int *ldvr, int *ilo, int *ihi, float *scale, float *abnrm, float *rconde,
                        float *rcondv, float _Complex *work, int *lwork, float *rwork, int *info);
FBR_EXPORT void zgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n,
                        double _Complex *a, int *lda, double _Complex *w, double _Complex *vl, int *ldvl,
                        double _Complex *vr, int *ldvr, int *ilo, int *ihi, double *scale, double *abnrm,
                        double *rconde, double *rcondv, double _Complex *work, int *lwork, double *rwork, int *info);
FBR_EXPORT void dggevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, const int *n,
                        double *a, const int *lda, double *b, const int *ldb, double *alphar, double *alphai,
                        double *beta, double *vl, const int *ldvl, double *vr, const int *ldvr, int *ilo, int *ihi,
                        double *lscale, double *rscale, double *abnrm, double *bbnrm, double *rconde, double *rcondv,
                        double *work, const int *lwork, int *iwork, int *bwork, int *info);
typedef int (*dggesx_sel_t)(double *alphar, double *alphai, double *beta);
FBR_EXPORT void dggesx_(char *jobvsl, char *jobvsr, char *sort, dggesx_sel_t selctg, char *sense, int *n, double *a,
                        int *lda, double *b, int *ldb, int *sdim, double *alphar, double *alphai, double *beta,
                        double *vsl, int *ldvsl, double *vsr, int *ldvsr, double *rconde, double *rcondv, double *work,
                        int *lwork, int *iwork, int *liwork, int *bwork, int *info);

/**
 * Generalized Hessenberg Reduction (4 operations)
 * Reduces a matrix pair to Hessenberg-triangular form.
 */
FBR_EXPORT void sgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, float *a, int *lda, float *b,
                        int *ldb, float *q, int *ldq, float *z, int *ldz, int *info);
FBR_EXPORT void dgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, double *a, int *lda,
                        double *b, int *ldb, double *q, int *ldq, double *z, int *ldz, int *info);
FBR_EXPORT void cgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, float _Complex *a, int *lda,
                        float _Complex *b, int *ldb, float _Complex *q, int *ldq, float _Complex *z, int *ldz,
                        int *info);
FBR_EXPORT void zgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, double _Complex *a, int *lda,
                        double _Complex *b, int *ldb, double _Complex *q, int *ldq, double _Complex *z, int *ldz,
                        int *info);

/**
 * Generalized Schur Reordering (4 operations)
 * Reorders 1x1 blocks in a generalized Schur form.
 */
FBR_EXPORT void stgexc_(int *wantq, int *wantz, int *n, float *a, int *lda, float *b, int *ldb, float *q, int *ldq,
                        float *z, int *ldz, int *ifst, int *ilst, float *work, int *lwork, int *info);
FBR_EXPORT void dtgexc_(int *wantq, int *wantz, int *n, double *a, int *lda, double *b, int *ldb, double *q, int *ldq,
                        double *z, int *ldz, int *ifst, int *ilst, double *work, int *lwork, int *info);
FBR_EXPORT void ctgexc_(int *wantq, int *wantz, int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb,
                        float _Complex *q, int *ldq, float _Complex *z, int *ldz, int *ifst, int *ilst, int *info);
FBR_EXPORT void ztgexc_(int *wantq, int *wantz, int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb,
                        double _Complex *q, int *ldq, double _Complex *z, int *ldz, int *ifst, int *ilst, int *info);

/**
 * Generalized Schur Selection and Condition Estimates (4 operations)
 * Counts selected eigenvalues and exposes simplified reciprocal estimates.
 */
FBR_EXPORT void stgsen_(const int *ijob, const int *wantq, const int *wantz, const int *select, const int *n, float *s,
                        const int *lds, float *t, const int *ldt, float *alphar, float *alphai, float *beta, float *q,
                        const int *ldq, float *z, const int *ldz, int *m, float *pl, float *pr, float *dif, float *work,
                        const int *lwork, int *iwork, const int *liwork, int *info);
FBR_EXPORT void dtgsen_(const int *ijob, const int *wantq, const int *wantz, const int *select, const int *n, double *s,
                        const int *lds, double *t, const int *ldt, double *alphar, double *alphai, double *beta,
                        double *q, const int *ldq, double *z, const int *ldz, int *m, double *pl, double *pr,
                        double *dif, double *work, const int *lwork, int *iwork, const int *liwork, int *info);
FBR_EXPORT void ctgsen_(int *ijob, int *wantq, int *wantz, const int *select, int *n, float _Complex *a, int *lda,
                        float _Complex *b, int *ldb, float _Complex *alpha, float *beta, float _Complex *q, int *ldq,
                        float _Complex *z, int *ldz, int *m, float *pl, float *pr, float *dif, float _Complex *work,
                        int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void ztgsen_(int *ijob, int *wantq, int *wantz, const int *select, int *n, double _Complex *a, int *lda,
                        double _Complex *b, int *ldb, double _Complex *alpha, double *beta, double _Complex *q,
                        int *ldq, double _Complex *z, int *ldz, int *m, double *pl, double *pr, double *dif,
                        double _Complex *work, int *lwork, int *iwork, int *liwork, int *info);

/**
 * Generalized Eigenvalue Condition Estimates (4 operations)
 * Returns simplified reciprocal estimates for selected generalized Schur pairs.
 */
FBR_EXPORT void stgsna_(char *job, char *howmny, int *select, int *n, const float *a, int *lda, const float *b,
                        int *ldb, const float *vl, int *ldvl, const float *vr, int *ldvr, float *s, float *dif, int *mm,
                        int *m, float *work, int *lwork, int *iwork, int *info);
FBR_EXPORT void dtgsna_(char *job, char *howmny, int *select, int *n, const double *a, int *lda, const double *b,
                        int *ldb, const double *vl, int *ldvl, const double *vr, int *ldvr, double *s, double *dif,
                        int *mm, int *m, double *work, int *lwork, int *iwork, int *info);
FBR_EXPORT void ctgsna_(char *job, char *howmny, int *select, int *n, const float _Complex *a, int *lda,
                        const float _Complex *b, int *ldb, const float _Complex *vl, int *ldvl,
                        const float _Complex *vr, int *ldvr, float *s, float *dif, int *mm, int *m,
                        float _Complex *work, int *lwork, int *iwork, int *info);
FBR_EXPORT void ztgsna_(char *job, char *howmny, int *select, int *n, const double _Complex *a, int *lda,
                        const double _Complex *b, int *ldb, const double _Complex *vl, int *ldvl,
                        const double _Complex *vr, int *ldvr, double *s, double *dif, int *mm, int *m,
                        double _Complex *work, int *lwork, int *iwork, int *info);

/**
 * Generalized Sylvester Equation Solvers (8 operations)
 * Solves simplified 1x1 coupled generalized Sylvester systems in worker and driver forms.
 */
FBR_EXPORT void stgsy2_(char *trans, int *ijob, int *m, int *n, const float *a, int *lda, const float *b, int *ldb,
                        float *c, int *ldc, const float *d, int *ldd, const float *e, int *lde, float *f, int *ldf,
                        float *scale, float *rdsum, float *rdscal, int *iwork, int *pq, int *info);
FBR_EXPORT void dtgsy2_(char *trans, int *ijob, int *m, int *n, const double *a, int *lda, const double *b, int *ldb,
                        double *c, int *ldc, const double *d, int *ldd, const double *e, int *lde, double *f, int *ldf,
                        double *scale, double *rdsum, double *rdscal, int *iwork, int *pq, int *info);
FBR_EXPORT void ctgsy2_(char *trans, int *ijob, int *m, int *n, const float _Complex *a, int *lda,
                        const float _Complex *b, int *ldb, float _Complex *c, int *ldc, const float _Complex *d,
                        int *ldd, const float _Complex *e, int *lde, float _Complex *f, int *ldf, float *scale,
                        float *rdsum, float *rdscal, int *iwork, int *pq, int *info);
FBR_EXPORT void ztgsy2_(char *trans, int *ijob, int *m, int *n, const double _Complex *a, int *lda,
                        const double _Complex *b, int *ldb, double _Complex *c, int *ldc, const double _Complex *d,
                        int *ldd, const double _Complex *e, int *lde, double _Complex *f, int *ldf, double *scale,
                        double *rdsum, double *rdscal, int *iwork, int *pq, int *info);
FBR_EXPORT void stgsyl_(char *trans, int *ijob, int *m, int *n, const float *a, int *lda, const float *b, int *ldb,
                        float *c, int *ldc, const float *d, int *ldd, const float *e, int *lde, float *f, int *ldf,
                        float *scale, float *dif, float *work, int *lwork, int *iwork, int *info);
FBR_EXPORT void dtgsyl_(char *trans, int *ijob, int *m, int *n, const double *a, int *lda, const double *b, int *ldb,
                        double *c, int *ldc, const double *d, int *ldd, const double *e, int *lde, double *f, int *ldf,
                        double *scale, double *dif, double *work, int *lwork, int *iwork, int *info);
FBR_EXPORT void ctgsyl_(char *trans, int *ijob, int *m, int *n, const float _Complex *a, int *lda,
                        const float _Complex *b, int *ldb, float _Complex *c, int *ldc, const float _Complex *d,
                        int *ldd, const float _Complex *e, int *lde, float _Complex *f, int *ldf, float *scale,
                        float *dif, float _Complex *work, int *lwork, int *iwork, int *info);
FBR_EXPORT void ztgsyl_(char *trans, int *ijob, int *m, int *n, const double _Complex *a, int *lda,
                        const double _Complex *b, int *ldb, double _Complex *c, int *ldc, const double _Complex *d,
                        int *ldd, const double _Complex *e, int *lde, double _Complex *f, int *ldf, double *scale,
                        double *dif, double _Complex *work, int *lwork, int *iwork, int *info);

/**
 * Generalized QR/RQ Factorization (8 operations)
 * Coupled factorizations used by GGLM/GGLSE drivers.
 */
FBR_EXPORT void sggqrf_(int *n, int *m, int *p, float *a, int *lda, float *taua, float *b, int *ldb, float *taub,
                        float *work, int *lwork, int *info);
FBR_EXPORT void dggqrf_(int *n, int *m, int *p, double *a, int *lda, double *taua, double *b, int *ldb, double *taub,
                        double *work, int *lwork, int *info);
FBR_EXPORT void cggqrf_(int *n, int *m, int *p, float _Complex *a, int *lda, float _Complex *taua, float _Complex *b,
                        int *ldb, float _Complex *taub, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void zggqrf_(int *n, int *m, int *p, double _Complex *a, int *lda, double _Complex *taua, double _Complex *b,
                        int *ldb, double _Complex *taub, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void sggrqf_(int *m, int *p, int *n, float *a, int *lda, float *taua, float *b, int *ldb, float *taub,
                        float *work, int *lwork, int *info);
FBR_EXPORT void dggrqf_(int *m, int *p, int *n, double *a, int *lda, double *taua, double *b, int *ldb, double *taub,
                        double *work, int *lwork, int *info);
FBR_EXPORT void cggrqf_(int *m, int *p, int *n, float _Complex *a, int *lda, float _Complex *taua, float _Complex *b,
                        int *ldb, float _Complex *taub, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void zggrqf_(int *m, int *p, int *n, double _Complex *a, int *lda, double _Complex *taua, double _Complex *b,
                        int *ldb, double _Complex *taub, double _Complex *work, int *lwork, int *info);

/**
 * LQ Factorization (20 operations)
 * Householder reflector-based LQ decomposition
 */
FBR_EXPORT void sgelq2_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *info);
FBR_EXPORT void dgelq2_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *info);
FBR_EXPORT void cgelq2_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work,
                        int *info);
FBR_EXPORT void zgelq2_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work,
                        int *info);
FBR_EXPORT void sgelqf_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void dgelqf_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
FBR_EXPORT void cgelqf_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work,
                        int *lwork, int *info);
FBR_EXPORT void zgelqf_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work,
                        int *lwork, int *info);
FBR_EXPORT void sorgl2_(int *m, int *n, int *k, float *a, int *lda, const float *tau, float *work, int *info);
FBR_EXPORT void dorgl2_(int *m, int *n, int *k, double *a, int *lda, const double *tau, double *work, int *info);
FBR_EXPORT void cungl2_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau,
                        float _Complex *work, int *info);
FBR_EXPORT void zungl2_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau,
                        double _Complex *work, int *info);
FBR_EXPORT void sorglq_(const int *m, const int *n, const int *k, float *a, const int *lda, const float *tau,
                        float *work, const int *lwork, int *info);
FBR_EXPORT void dorglq_(const int *m, const int *n, const int *k, double *a, const int *lda, const double *tau,
                        double *work, const int *lwork, int *info);
FBR_EXPORT void cunglq_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau,
                        float _Complex *work, int *lwork, int *info);
FBR_EXPORT void zunglq_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau,
                        double _Complex *work, int *lwork, int *info);
FBR_EXPORT void sormlq_(const char *side, const char *trans, const int *m, const int *n, const int *k, const float *a,
                        const int *lda, const float *tau, float *c, const int *ldc, float *work, const int *lwork,
                        int *info);
FBR_EXPORT void dormlq_(const char *side, const char *trans, const int *m, const int *n, const int *k, const double *a,
                        const int *lda, const double *tau, double *c, const int *ldc, double *work, const int *lwork,
                        int *info);
FBR_EXPORT void cunmlq_(char *side, char *trans, int *m, int *n, int *k, const float _Complex *a, int *lda,
                        const float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork,
                        int *info);
FBR_EXPORT void zunmlq_(char *side, char *trans, int *m, int *n, int *k, const double _Complex *a, int *lda,
                        const double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork,
                        int *info);

/**
 * RQ Factorization (20 operations)
 * Householder reflector-based RQ decomposition
 */
FBR_EXPORT void sgerq2_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *info);
FBR_EXPORT void dgerq2_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *info);
FBR_EXPORT void cgerq2_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work,
                        int *info);
FBR_EXPORT void zgerq2_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work,
                        int *info);
FBR_EXPORT void sgerqf_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void dgerqf_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
FBR_EXPORT void cgerqf_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work,
                        int *lwork, int *info);
FBR_EXPORT void zgerqf_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work,
                        int *lwork, int *info);
FBR_EXPORT void sorgr2_(int *m, int *n, int *k, float *a, int *lda, const float *tau, float *work, int *info);
FBR_EXPORT void dorgr2_(int *m, int *n, int *k, double *a, int *lda, const double *tau, double *work, int *info);
FBR_EXPORT void cungr2_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau,
                        float _Complex *work, int *info);
FBR_EXPORT void zungr2_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau,
                        double _Complex *work, int *info);
FBR_EXPORT void sorgrq_(int *m, int *n, int *k, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void dorgrq_(int *m, int *n, int *k, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
FBR_EXPORT void cungrq_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau,
                        float _Complex *work, int *lwork, int *info);
FBR_EXPORT void zungrq_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau,
                        double _Complex *work, int *lwork, int *info);
FBR_EXPORT void sormrq_(char *side, char *trans, int *m, int *n, int *k, float *a, int *lda, float *tau, float *c,
                        int *ldc, float *work, int *lwork, int *info);
FBR_EXPORT void dormrq_(char *side, char *trans, int *m, int *n, int *k, double *a, int *lda, double *tau, double *c,
                        int *ldc, double *work, int *lwork, int *info);
FBR_EXPORT void cunmrq_(char *side, char *trans, int *m, int *n, int *k, float _Complex *a, int *lda,
                        float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void zunmrq_(char *side, char *trans, int *m, int *n, int *k, double _Complex *a, int *lda,
                        double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork,
                        int *info);

/**
 * QL Factorization (20 operations)
 * Householder reflector-based QL decomposition
 */
FBR_EXPORT void sgeql2_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *info);
FBR_EXPORT void dgeql2_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *info);
FBR_EXPORT void cgeql2_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work,
                        int *info);
FBR_EXPORT void zgeql2_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work,
                        int *info);
FBR_EXPORT void sgeqlf_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void dgeqlf_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
FBR_EXPORT void cgeqlf_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work,
                        int *lwork, int *info);
FBR_EXPORT void zgeqlf_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work,
                        int *lwork, int *info);
FBR_EXPORT void sorg2l_(int *m, int *n, int *k, float *a, int *lda, const float *tau, float *work, int *info);
FBR_EXPORT void dorg2l_(int *m, int *n, int *k, double *a, int *lda, const double *tau, double *work, int *info);
FBR_EXPORT void cung2l_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau,
                        float _Complex *work, int *info);
FBR_EXPORT void zung2l_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau,
                        double _Complex *work, int *info);
FBR_EXPORT void sorgql_(const int *m, const int *n, const int *k, float *a, const int *lda, const float *tau,
                        float *work, const int *lwork, int *info);
FBR_EXPORT void dorgql_(const int *m, const int *n, const int *k, double *a, const int *lda, const double *tau,
                        double *work, const int *lwork, int *info);
FBR_EXPORT void cungql_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau,
                        float _Complex *work, int *lwork, int *info);
FBR_EXPORT void zungql_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau,
                        double _Complex *work, int *lwork, int *info);
FBR_EXPORT void sormql_(const char *side, const char *trans, const int *m, const int *n, const int *k, const float *a,
                        const int *lda, const float *tau, float *c, const int *ldc, float *work, const int *lwork,
                        int *info);
FBR_EXPORT void dormql_(const char *side, const char *trans, const int *m, const int *n, const int *k, const double *a,
                        const int *lda, const double *tau, double *c, const int *ldc, double *work, const int *lwork,
                        int *info);
FBR_EXPORT void cunmql_(char *side, char *trans, int *m, int *n, int *k, const float _Complex *a, int *lda,
                        const float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork,
                        int *info);
FBR_EXPORT void zunmql_(char *side, char *trans, int *m, int *n, int *k, const double _Complex *a, int *lda,
                        const double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork,
                        int *info);

/**
 * RZ Factorization (12 operations)
 * RZ decomposition (trapezoidal to upper triangular)
 */
FBR_EXPORT void stzrzf_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void dtzrzf_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
FBR_EXPORT void ctzrzf_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work,
                        int *lwork, int *info);
FBR_EXPORT void ztzrzf_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work,
                        int *lwork, int *info);
FBR_EXPORT void slatrz_(int *m, int *n, int *l, float *a, int *lda, float *tau, float *work);
FBR_EXPORT void dlatrz_(int *m, int *n, int *l, double *a, int *lda, double *tau, double *work);
FBR_EXPORT void clatrz_(int *m, int *n, int *l, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work);
FBR_EXPORT void zlatrz_(int *m, int *n, int *l, double _Complex *a, int *lda, double _Complex *tau,
                        double _Complex *work);
FBR_EXPORT void sormrz_(char *side, char *trans, int *m, int *n, int *k, int *l, const float *a, int *lda,
                        const float *tau, float *c, int *ldc, float *work, int *lwork, int *info);
FBR_EXPORT void dormrz_(char *side, char *trans, int *m, int *n, int *k, int *l, const double *a, int *lda,
                        const double *tau, double *c, int *ldc, double *work, int *lwork, int *info);
FBR_EXPORT void cunmrz_(char *side, char *trans, int *m, int *n, int *k, int *l, const float _Complex *a, int *lda,
                        const float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork,
                        int *info);
FBR_EXPORT void zunmrz_(char *side, char *trans, int *m, int *n, int *k, int *l, const double _Complex *a, int *lda,
                        const double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork,
                        int *info);

/**
 * Symmetric/Hermitian Eigenvalue - Reduction to Tridiagonal (12 operations)
 * SYTRD, HETRD, SYTD2, HETD2: Householder reduction
 */
FBR_EXPORT void ssytrd_(const char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, float *work,
                        int *lwork, int *info);
FBR_EXPORT void dsytrd_(const char *uplo, int *n, double *a, int *lda, double *d, double *e, double *tau, double *work,
                        int *lwork, int *info);
FBR_EXPORT void shetrd_(const char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, float *work,
                        int *lwork, int *info);
FBR_EXPORT void dhetrd_(const char *uplo, int *n, double *a, int *lda, double *d, double *e, double *tau, double *work,
                        int *lwork, int *info);
FBR_EXPORT void chetrd_(const char *uplo, int *n, float _Complex *a, int *lda, float *d, float *e, float _Complex *tau,
                        float _Complex *work, int *lwork, int *info);
FBR_EXPORT void zhetrd_(const char *uplo, int *n, double _Complex *a, int *lda, double *d, double *e,
                        double _Complex *tau, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void ssytd2_(char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, int *info);
FBR_EXPORT void dsytd2_(char *uplo, int *n, double *a, int *lda, double *d, double *e, double *tau, int *info);
FBR_EXPORT void shetd2_(char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, int *info);
FBR_EXPORT void chetd2_(char *uplo, int *n, float _Complex *a, int *lda, float *d, float *e, float _Complex *tau,
                        int *info);
FBR_EXPORT void dhetd2_(char *uplo, int *n, double *a, int *lda, double *d, double *e, double *tau, int *info);
FBR_EXPORT void zhetd2_(char *uplo, int *n, double _Complex *a, int *lda, double *d, double *e, double _Complex *tau,
                        int *info);

/**
 * Symmetric/Hermitian Eigenvalue - Tridiagonal Solver (52 operations)
 * QR algorithm, divide-and-conquer, RRR algorithm
 */
FBR_EXPORT void slaed0_(int *icompq, int *qsiz, int *n, float *d, float *e, float *q, int *ldq, float *qstore,
                        int *ldqs, float *work, int *iwork, int *info);
FBR_EXPORT void dlaed0_(int *icompq, int *qsiz, int *n, double *d, double *e, double *q, int *ldq, double *qstore,
                        int *ldqs, double *work, int *iwork, int *info);
FBR_EXPORT void slaed1_(int *n, float *d, float *q, int *ldq, int *indxq, float *rho, int *cutpnt, float *work,
                        int *iwork, int *info);
FBR_EXPORT void dlaed1_(int *n, double *d, double *q, int *ldq, int *indxq, double *rho, int *cutpnt, double *work,
                        int *iwork, int *info);
FBR_EXPORT void slaed2_(int *k, int *n, int *n1, float *d, float *q, int *ldq, int *indxq, float *rho, float *z,
                        float *dlamda, float *w, float *q2, int *indx, int *indxc, int *indxp, int *coltyp, int *info);
FBR_EXPORT void dlaed2_(int *k, int *n, int *n1, double *d, double *q, int *ldq, int *indxq, double *rho, double *z,
                        double *dlamda, double *w, double *q2, int *indx, int *indxc, int *indxp, int *coltyp,
                        int *info);
FBR_EXPORT void slaed3_(int *k, int *n, int *n1, float *d, float *q, int *ldq, float *rho, float *dlamda, float *q2,
                        int *indx, int *ctot, float *w, float *s, int *info);
FBR_EXPORT void dlaed3_(int *k, int *n, int *n1, double *d, double *q, int *ldq, double *rho, double *dlamda,
                        double *q2, int *indx, int *ctot, double *w, double *s, int *info);
FBR_EXPORT void slaed4_(int *n, int *i, float *d, float *z, float *delta, float *rho, float *dlam, int *info);
FBR_EXPORT void dlaed4_(int *n, int *i, double *d, double *z, double *delta, double *rho, double *dlam, int *info);
FBR_EXPORT void slaed5_(int *i, float *d, float *z, float *delta, float *rho, float *dlam);
FBR_EXPORT void dlaed5_(int *i, double *d, double *z, double *delta, double *rho, double *dlam);
FBR_EXPORT void slaed6_(int *kniter, int *orgati, float *rho, float *d, float *z, float *finit, float *tau, int *info);
FBR_EXPORT void dlaed6_(int *kniter, int *orgati, double *rho, double *d, double *z, double *finit, double *tau,
                        int *info);
FBR_EXPORT void slaed7_(int *icompq, int *n, int *qsiz, int *tlvls, int *curlvl, int *curpbm, float *d, float *q,
                        int *ldq, int *indxq, float *rho, int *cutpnt, float *qstore, int *qptr, int *prmptr, int *perm,
                        int *givptr, int *givcol, float *givnum, float *work, int *iwork, int *info);
FBR_EXPORT void dlaed7_(int *icompq, int *n, int *qsiz, int *tlvls, int *curlvl, int *curpbm, double *d, double *q,
                        int *ldq, int *indxq, double *rho, int *cutpnt, double *qstore, int *qptr, int *prmptr,
                        int *perm, int *givptr, int *givcol, double *givnum, double *work, int *iwork, int *info);
FBR_EXPORT void slaed8_(int *icompq, int *k, int *n, int *qsiz, float *d, float *q, int *ldq, int *indxq, float *rho,
                        int *cutpnt, float *z, float *dlamda, float *q2, int *ldq2, float *w, int *perm, int *givptr,
                        int *givcol, float *givnum, int *indxp, int *indx, int *info);
FBR_EXPORT void dlaed8_(int *icompq, int *k, int *n, int *qsiz, double *d, double *q, int *ldq, int *indxq, double *rho,
                        int *cutpnt, double *z, double *dlamda, double *q2, int *ldq2, double *w, int *perm,
                        int *givptr, int *givcol, double *givnum, int *indxp, int *indx, int *info);
FBR_EXPORT void slaed9_(int *k, int *kstart, int *kstop, int *n, float *d, float *q, int *ldq, float *rho,
                        float *dlamda, float *w, float *s, int *lds, int *info);
FBR_EXPORT void dlaed9_(int *k, int *kstart, int *kstop, int *n, double *d, double *q, int *ldq, double *rho,
                        double *dlamda, double *w, double *s, int *lds, int *info);
FBR_EXPORT void ssterf_(const int *n, float *d, float *e, int *info);
FBR_EXPORT void dsterf_(const int *n, double *d, double *e, int *info);
FBR_EXPORT void sstebz_(const char *range, const char *order, const int *n, const float *vl, const float *vu,
                        const int *il, const int *iu, const float *abstol, const float *d, const float *e, int *m,
                        int *nsplit, float *w, int *iblock, int *isplit, float *work, int *iwork, int *info);
FBR_EXPORT void dstebz_(const char *range, const char *order, const int *n, const double *vl, const double *vu,
                        const int *il, const int *iu, const double *abstol, const double *d, const double *e, int *m,
                        int *nsplit, double *w, int *iblock, int *isplit, double *work, int *iwork, int *info);
FBR_EXPORT void sstedc_(const char *compz, const int *n, float *d, float *e, float *z, const int *ldz, float *work,
                        const int *lwork, int *iwork, const int *liwork, int *info);
FBR_EXPORT void dstedc_(const char *compz, const int *n, double *d, double *e, double *z, const int *ldz, double *work,
                        const int *lwork, int *iwork, const int *liwork, int *info);
FBR_EXPORT void cstedc_(char *compz, int *n, float *d, float *e, float _Complex *z, int *ldz, float _Complex *work,
                        int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void zstedc_(char *compz, int *n, double *d, double *e, double _Complex *z, int *ldz, double _Complex *work,
                        int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void sstein_(const int *n, const float *d, const float *e, const int *m, float *w, const int *iblock,
                        const int *isplit, float *z, const int *ldz, float *work, int *iwork, int *ifail, int *info);
FBR_EXPORT void dstein_(const int *n, const double *d, const double *e, const int *m, double *w, const int *iblock,
                        const int *isplit, double *z, const int *ldz, double *work, int *iwork, int *ifail, int *info);
FBR_EXPORT void cstein_(int *n, const float *d, const float *e, int *m, const float *w, const int *iblock,
                        const int *isplit, float _Complex *z, int *ldz, float *work, int *iwork, int *ifail, int *info);
FBR_EXPORT void zstein_(int *n, const double *d, const double *e, int *m, const double *w, const int *iblock,
                        const int *isplit, double _Complex *z, int *ldz, double *work, int *iwork, int *ifail,
                        int *info);
FBR_EXPORT void sstegr_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu,
                        float *abstol, int *m, float *w, float *z, int *ldz, int *isuppz, float *work, int *lwork,
                        int *iwork, int *liwork, int *info);
FBR_EXPORT void dstegr_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu, int *il, int *iu,
                        double *abstol, int *m, double *w, double *z, int *ldz, int *isuppz, double *work, int *lwork,
                        int *iwork, int *liwork, int *info);
FBR_EXPORT void cstegr_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu,
                        float *abstol, int *m, float *w, float _Complex *z, int *ldz, int *isuppz, float *work,
                        int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void zstegr_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu, int *il, int *iu,
                        double *abstol, int *m, double *w, double _Complex *z, int *ldz, int *isuppz, double *work,
                        int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void sstev2_(const float *a, const float *b, const float *c, float *w1, float *w2, float *cs1, float *sn1,
                        int *info);
FBR_EXPORT void dstev2_(const double *a, const double *b, const double *c, double *w1, double *w2, double *cs1,
                        double *sn1, int *info);
FBR_EXPORT void sstev3_(const int *n, float *d, float *e, float *w, float *z, const int *ldz, int *info);
FBR_EXPORT void dstev3_(const int *n, double *d, double *e, double *w, double *z, const int *ldz, int *info);
FBR_EXPORT void sstev_(const char *jobz, const int *n, float *d, float *e, float *z, const int *ldz, float *work,
                       int *info);
FBR_EXPORT void dstev_(const char *jobz, const int *n, double *d, double *e, double *z, const int *ldz, double *work,
                       int *info);
FBR_EXPORT void ssteqr_(char *compz, int *n, float *d, float *e, float *z, int *ldz, float *work, int *info);
FBR_EXPORT void dsteqr_(char *compz, int *n, double *d, double *e, double *z, int *ldz, double *work, int *info);
FBR_EXPORT void csteqr_(char *compz, int *n, float *d, float *e, float _Complex *z, int *ldz, float *work, int *info);
FBR_EXPORT void zsteqr_(char *compz, int *n, double *d, double *e, double _Complex *z, int *ldz, double *work,
                        int *info);
FBR_EXPORT void sstevd_(char *jobz, int *n, float *d, float *e, float *z, int *ldz, float *work, int *lwork, int *iwork,
                        int *liwork, int *info);
FBR_EXPORT void dstevd_(char *jobz, int *n, double *d, double *e, double *z, int *ldz, double *work, int *lwork,
                        int *iwork, int *liwork, int *info);
FBR_EXPORT void sstevr_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu,
                        float *abstol, int *m, float *w, float *z, int *ldz, int *isuppz, float *work, int *lwork,
                        int *iwork, int *liwork, int *info);
FBR_EXPORT void dstevr_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu, int *il, int *iu,
                        double *abstol, int *m, double *w, double *z, int *ldz, int *isuppz, double *work, int *lwork,
                        int *iwork, int *liwork, int *info);
FBR_EXPORT void sstevx_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu,
                        float *abstol, int *m, float *w, float *z, int *ldz, float *work, int *iwork, int *info);
FBR_EXPORT void dstevx_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu, int *il, int *iu,
                        double *abstol, int *m, double *w, double *z, int *ldz, double *work, int *iwork, int *info);

/**
 * Non-Symmetric Eigenvalue - Hessenberg Reduction (20 operations)
 * GEHRD: Householder reduction to Hessenberg form
 */
FBR_EXPORT void sgehrd_(const int *n, const int *ilo, const int *ihi, float *A, const int *lda, float *tau, float *work,
                        const int *lwork, int *info);
FBR_EXPORT void dgehrd_(int *n, int *ilo, int *ihi, double *a, int *lda, double *tau, double *work, int *lwork,
                        int *info);
FBR_EXPORT void cgehrd_(int *n, int *ilo, int *ihi, float _Complex *A, int *lda, float _Complex *tau,
                        float _Complex *work, int *lwork, int *info);
FBR_EXPORT void zgehrd_(int *n, int *ilo, int *ihi, double _Complex *A, int *lda, double _Complex *tau,
                        double _Complex *work, int *lwork, int *info);
FBR_EXPORT float slanhs_(const char *norm, const int *n, const float *a, const int *lda, float *work);
FBR_EXPORT double dlanhs_(const char *norm, const int *n, const double *a, const int *lda, double *work);
FBR_EXPORT float clanhs_(const char *norm, const int *n, const float _Complex *a, const int *lda, float *work);
FBR_EXPORT double zlanhs_(const char *norm, const int *n, const double _Complex *a, const int *lda, double *work);
FBR_EXPORT void slanb_(const char *norm, int *n, int *k, float *ab, int *ldab, float *work, float *result);
FBR_EXPORT void dlanb_(const char *norm, int *n, int *k, double *ab, int *ldab, double *work, double *result);
FBR_EXPORT float clanht_(char *norm, int *n, float *d, float _Complex *e);
FBR_EXPORT double zlanht_(char *norm, int *n, double *d, double _Complex *e);
FBR_EXPORT void sgehd2_(int *n, int *ilo, int *ihi, float *A, int *lda, float *tau, float *work, int *info);
FBR_EXPORT void dgehd2_(int *n, int *ilo, int *ihi, double *A, int *lda, double *tau, double *work, int *info);
FBR_EXPORT void cgehd2_(int *n, int *ilo, int *ihi, float _Complex *A, int *lda, float _Complex *tau,
                        float _Complex *work, int *info);
FBR_EXPORT void zgehd2_(int *n, int *ilo, int *ihi, double _Complex *A, int *lda, double _Complex *tau,
                        double _Complex *work, int *info);
FBR_EXPORT void sorghr_(int *n, int *ilo, int *ihi, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void dorghr_(int *n, int *ilo, int *ihi, double *a, int *lda, double *tau, double *work, int *lwork,
                        int *info);
FBR_EXPORT void cunghr_(int *n, int *ilo, int *ihi, float _Complex *a, int *lda, const float _Complex *tau,
                        float _Complex *work, int *lwork, int *info);
FBR_EXPORT void zunghr_(int *n, int *ilo, int *ihi, double _Complex *a, int *lda, const double _Complex *tau,
                        double _Complex *work, int *lwork, int *info);
FBR_EXPORT void sormhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, float *a, int *lda, float *tau,
                        float *c, int *ldc, float *work, int *lwork, int *info);
FBR_EXPORT void dormhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, double *a, int *lda, double *tau,
                        double *c, int *ldc, double *work, int *lwork, int *info);
FBR_EXPORT void cunmhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, float _Complex *a, int *lda,
                        float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void zunmhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, double _Complex *a, int *lda,
                        double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork,
                        int *info);
FBR_EXPORT void sgebd2_(int *m, int *n, float *a, int *lda, float *d, float *e, float *tauq, float *taup, float *work,
                        int *info);
FBR_EXPORT void dgebd2_(int *m, int *n, double *a, int *lda, double *d, double *e, double *tauq, double *taup,
                        double *work, int *info);
FBR_EXPORT void cgebd2_(int *m, int *n, float _Complex *a, int *lda, float *d, float *e, float _Complex *tauq,
                        float _Complex *taup, float _Complex *work, int *info);
FBR_EXPORT void zgebd2_(int *m, int *n, double _Complex *a, int *lda, double *d, double *e, double _Complex *tauq,
                        double _Complex *taup, double _Complex *work, int *info);
FBR_EXPORT void sgebrd_(const int *m, const int *n, float *A, const int *lda, float *d, float *e, float *tauq,
                        float *taup, float *work, const int *lwork, int *info);
FBR_EXPORT void dgebrd_(const int *m, const int *n, double *A, const int *lda, double *d, double *e, double *tauq,
                        double *taup, double *work, const int *lwork, int *info);
FBR_EXPORT void cgebrd_(int *m, int *n, float _Complex *a, int *lda, float *d, float *e, float _Complex *tauq,
                        float _Complex *taup, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void zgebrd_(int *m, int *n, double _Complex *a, int *lda, double *d, double *e, double _Complex *tauq,
                        double _Complex *taup, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void slabrd_(int *m, int *n, int *nb, float *a, int *lda, float *d, float *e, float *tauq, float *taup,
                        float *x, int *ldx, float *y, int *ldy);
FBR_EXPORT void dlabrd_(int *m, int *n, int *nb, double *a, int *lda, double *d, double *e, double *tauq, double *taup,
                        double *x, int *ldx, double *y, int *ldy);
FBR_EXPORT void clabrd_(int *m, int *n, int *nb, float _Complex *a, int *lda, float *d, float *e, float _Complex *tauq,
                        float _Complex *taup, float _Complex *x, int *ldx, float _Complex *y, int *ldy);
FBR_EXPORT void zlabrd_(int *m, int *n, int *nb, double _Complex *a, int *lda, double *d, double *e,
                        double _Complex *tauq, double _Complex *taup, double _Complex *x, int *ldx, double _Complex *y,
                        int *ldy);
FBR_EXPORT void sorgbr_(const char *vect, const int *m, const int *n, const int *k, float *a, const int *lda,
                        const float *tau, float *work, const int *lwork, int *info);
FBR_EXPORT void dorgbr_(const char *vect, const int *m, const int *n, const int *k, double *a, const int *lda,
                        const double *tau, double *work, const int *lwork, int *info);
FBR_EXPORT void cungbr_(char *vect, int *m, int *n, int *k, float _Complex *a, int *lda, float _Complex *tau,
                        float _Complex *work, int *lwork, int *info);
FBR_EXPORT void zungbr_(char *vect, int *m, int *n, int *k, double _Complex *a, int *lda, double _Complex *tau,
                        double _Complex *work, int *lwork, int *info);
FBR_EXPORT void sormbr_(char *vect, char *side, char *trans, int *m, int *n, int *k, float *a, int *lda, float *tau,
                        float *c, int *ldc, float *work, int *lwork, int *info);
FBR_EXPORT void dormbr_(char *vect, char *side, char *trans, int *m, int *n, int *k, double *a, int *lda, double *tau,
                        double *c, int *ldc, double *work, int *lwork, int *info);
FBR_EXPORT void cunmbr_(char *vect, char *side, char *trans, int *m, int *n, int *k, float _Complex *a, int *lda,
                        float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void zunmbr_(char *vect, char *side, char *trans, int *m, int *n, int *k, double _Complex *a, int *lda,
                        double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork,
                        int *info);
FBR_EXPORT void sorgtr_(char *uplo, int *n, float *a, int *lda, const float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void dorgtr_(char *uplo, int *n, double *a, int *lda, const double *tau, double *work, int *lwork,
                        int *info);
FBR_EXPORT void cungtr_(char *uplo, int *n, float _Complex *a, int *lda, const float _Complex *tau,
                        float _Complex *work, int *lwork, int *info);
FBR_EXPORT void zungtr_(char *uplo, int *n, double _Complex *a, int *lda, const double _Complex *tau,
                        double _Complex *work, int *lwork, int *info);

/**
 * Non-Symmetric Eigenvalue - Schur Form (12 operations)
 * HSEQR: QR algorithm for Schur factorization
 * TREVC: Eigenvector computation from Schur form
 */
FBR_EXPORT void shseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *wr, float *wi,
                        float *z, int *ldz, float *work, int *lwork, int *info);
FBR_EXPORT void dhseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *wr, double *wi,
                        double *z, int *ldz, double *work, int *lwork, int *info);
FBR_EXPORT void chseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, float _Complex *h, int *ldh,
                        float _Complex *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void zhseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double _Complex *h, int *ldh,
                        double _Complex *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void slaqtr_(const int *ltran, const int *lreal, const int *n, const float *t, const int *ldt,
                        const float *b, const float *w, float *scale, float *x, float *work, int *info);
FBR_EXPORT void dlaqtr_(const int *ltran, const int *lreal, const int *n, const double *t, const int *ldt,
                        const double *b, const double *w, double *scale, double *x, double *work, int *info);
FBR_EXPORT void strevc_(char *side, char *howmny, int *select, int *n, const float *t, int *ldt, float *vl, int *ldvl,
                        float *vr, int *ldvr, int *mm, int *m, float *work, int *info);
FBR_EXPORT void dtrevc_(char *side, char *howmny, int *select, int *n, const double *t, int *ldt, double *vl, int *ldvl,
                        double *vr, int *ldvr, int *mm, int *m, double *work, int *info);
FBR_EXPORT void ctrevc_(char *side, char *howmny, int *select, int *n, const float _Complex *t, int *ldt,
                        float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr, int *mm, int *m,
                        float _Complex *work, float *rwork, int *info);
FBR_EXPORT void ztrevc_(char *side, char *howmny, int *select, int *n, const double _Complex *t, int *ldt,
                        double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr, int *mm, int *m,
                        double _Complex *work, double *rwork, int *info);

/**
 * Non-Symmetric Eigenvalue - Balancing (8 operations)
 * GEBAL, GEBAK: Balance matrix and transform eigenvectors
 */
FBR_EXPORT void sgebal_(char *job, int *n, float *a, int *lda, int *ilo, int *ihi, float *scale, int *info);
FBR_EXPORT void dgebal_(char *job, int *n, double *a, int *lda, int *ilo, int *ihi, double *scale, int *info);
FBR_EXPORT void cgebal_(char *job, int *n, float _Complex *a, int *lda, int *ilo, int *ihi, float *scale, int *info);
FBR_EXPORT void zgebal_(char *job, int *n, double _Complex *a, int *lda, int *ilo, int *ihi, double *scale, int *info);
FBR_EXPORT void sgebak_(char *job, char *side, int *n, int *ilo, int *ihi, float *scale, int *m, float *v, int *ldv,
                        int *info);
FBR_EXPORT void dgebak_(char *job, char *side, int *n, int *ilo, int *ihi, double *scale, int *m, double *v, int *ldv,
                        int *info);
FBR_EXPORT void cgebak_(char *job, char *side, int *n, int *ilo, int *ihi, float *scale, int *m, float _Complex *v,
                        int *ldv, int *info);
FBR_EXPORT void zgebak_(char *job, char *side, int *n, int *ilo, int *ihi, double *scale, int *m, double _Complex *v,
                        int *ldv, int *info);

/**
 * SVD Computational (10 operations)
 * LASD0-LASD4: Divide-and-conquer bidiagonal SVD stages
 */
FBR_EXPORT void sbdsqr_(const char *uplo, const int *n, const int *ncvt, const int *nru, const int *ncc, float *d,
                        float *e, float *vt, const int *ldvt, float *u, const int *ldu, float *c, const int *ldc,
                        float *work, int *info);
FBR_EXPORT void dbdsqr_(const char *uplo, const int *n, const int *ncvt, const int *nru, const int *ncc, double *d,
                        double *e, double *vt, const int *ldvt, double *u, const int *ldu, double *c, const int *ldc,
                        double *work, int *info);
FBR_EXPORT void cbdsqr_(char *uplo, int *n, int *ncvt, int *nru, int *ncc, float *d, float *e, float _Complex *vt,
                        int *ldvt, float _Complex *u, int *ldu, float _Complex *c, int *ldc, float *rwork, int *info);
FBR_EXPORT void zbdsqr_(char *uplo, int *n, int *ncvt, int *nru, int *ncc, double *d, double *e, double _Complex *vt,
                        int *ldvt, double _Complex *u, int *ldu, double _Complex *c, int *ldc, double *rwork,
                        int *info);
FBR_EXPORT void slasd0_(const int *n, const int *sqre, float *d, const float *e, float *u, const int *ldu, float *vt,
                        const int *ldvt, const int *smlsiz, int *iwork, float *work, int *info);
FBR_EXPORT void dlasd0_(const int *n, const int *sqre, double *d, const double *e, double *u, const int *ldu,
                        double *vt, const int *ldvt, const int *smlsiz, int *iwork, double *work, int *info);
FBR_EXPORT void slasd1_(int *nl, int *nr, int *sqre, float *d, float *alpha, float *beta, float *u, int *ldu, float *vt,
                        int *ldvt, int *idxq, int *iwork, float *work, int *info);
FBR_EXPORT void dlasd1_(int *nl, int *nr, int *sqre, double *d, double *alpha, double *beta, double *u, int *ldu,
                        double *vt, int *ldvt, int *idxq, int *iwork, double *work, int *info);
FBR_EXPORT void slasd2_(const int *nl, const int *nr, const int *sqre, int *k, float *d, float *z, float *alpha,
                        float *beta, float *u, const int *ldu, float *vt, const int *ldvt, float *dsigma, float *u2,
                        const int *ldu2, float *vt2, const int *ldvt2, int *idxp, int *idx, int *idxc, int *idxq,
                        int *coltyp, int *info);
FBR_EXPORT void dlasd2_(const int *nl, const int *nr, const int *sqre, int *k, double *d, double *z, double *alpha,
                        double *beta, double *u, const int *ldu, double *vt, const int *ldvt, double *dsigma,
                        double *u2, const int *ldu2, double *vt2, const int *ldvt2, int *idxp, int *idx, int *idxc,
                        int *idxq, int *coltyp, int *info);
FBR_EXPORT void slasd3_(const int *nl, const int *nr, const int *sqre, const int *k, float *d, float *q, const int *ldq,
                        float *dsigma, float *u, const int *ldu, float *u2, const int *ldu2, float *vt, const int *ldvt,
                        float *vt2, const int *ldvt2, int *idxc, int *ctypes, float *z, int *info);
FBR_EXPORT void dlasd3_(int *nl, int *nr, int *sqre, int *k, double *d, double *q, int *ldq, double *dsigma, double *u,
                        int *ldu, double *u2, int *ldu2, double *vt, int *ldvt, double *vt2, int *ldvt2, int *idxc,
                        int *ctot, double *z, int *info);
FBR_EXPORT void slasd4_(int *n, float *d, float *z, float *delta, float *rho, float *sigma, float *work, int *info);
FBR_EXPORT void dlasd4_(int *n, double *d, double *z, double *delta, double *rho, double *sigma, double *work,
                        int *info);
FBR_EXPORT void slasda_(int *icompq, int *smlsiz, int *n, int *sqre, float *d, float *e, float *u, int *ldu, float *vt,
                        int *ldvt, int *k, float *difl, float *difr, float *z, float *zw, float *work, int *iwork,
                        int *info);
FBR_EXPORT void dlasda_(int *icompq, int *smlsiz, int *n, int *sqre, double *d, double *e, double *u, int *ldu,
                        double *vt, int *ldvt, int *k, double *difl, double *difr, double *z, double *zw, double *work,
                        int *iwork, int *info);
FBR_EXPORT void slasdq_(const char *uplo, int *sqre, int *n, int *ncvt, int *nru, int *ncc, float *d, float *e,
                        float *vt, int *ldvt, float *u, int *ldu, float *c, int *ldc, float *work, int *info);
FBR_EXPORT void dlasdq_(const char *uplo, int *sqre, int *n, int *ncvt, int *nru, int *ncc, double *d, double *e,
                        double *vt, int *ldvt, double *u, int *ldu, double *c, int *ldc, double *work, int *info);
FBR_EXPORT void slasdt_(int *n, int *lvl, int *lnode, int *inode, int *ndiml, int *ndimr, int *msub);
FBR_EXPORT void dlasdt_(int *n, int *lvl, int *lnode, int *inode, int *ndiml, int *ndimr, int *msub);
FBR_EXPORT void slasdx_(int *icompq, int *nl, int *nr, int *sqre, float *d, float *z, float *deltak, float *delta,
                        float *rho, int *nk, float *z2, float *work, int *info);
FBR_EXPORT void dlasdx_(int *icompq, int *nl, int *nr, int *sqre, double *d, double *z, double *deltak, double *delta,
                        double *rho, int *nk, double *z2, double *work, int *info);
FBR_EXPORT void slasq1_(int *n, float *d, float *e, float *work, int *info);
FBR_EXPORT void dlasq1_(int *n, double *d, double *e, double *work, int *info);
FBR_EXPORT void slasq2_(int *n, float *z, int *info);
FBR_EXPORT void dlasq2_(int *n, double *z, int *info);
FBR_EXPORT void slasq3_(int *i0, int *n0, float *z, int *pp, float *dmin, float *sigma, float *desig, float *qmax,
                        int *nfail, int *iter, int *ndiv, int *ieee, int *ttype, float *dmin1, float *dmin2, float *dn,
                        float *dn1, float *dn2, float *g, float *tau);
FBR_EXPORT void dlasq3_(int *i0, int *n0, double *z, int *pp, double *dmin, double *sigma, double *desig, double *qmax,
                        int *nfail, int *iter, int *ndiv, int *ieee, int *ttype, double *dmin1, double *dmin2,
                        double *dn, double *dn1, double *dn2, double *g, double *tau);
FBR_EXPORT void slarrf_(int *n, float *d, float *l, float *ld, int *clstrt, int *clend, float *w, float *wgap,
                        float *werr, float *spdiam, float *clgapl, float *clgapr, float *pivmin, float *sigma,
                        float *dplus, float *lplus, float *work, int *info);
FBR_EXPORT void dlarrf_(int *n, double *d, double *l, double *ld, int *clstrt, int *clend, double *w, double *wgap,
                        double *werr, double *spdiam, double *clgapl, double *clgapr, double *pivmin, double *sigma,
                        double *dplus, double *lplus, double *work, int *info);

/**
 * Generalized Eigenvalue - Reduction (4 operations)
 * SYGST, HEGST: Reduce generalized eigenvalue to standard form
 */
FBR_EXPORT void ssygst_(int *itype, const char *uplo, int *n, float *a, int *lda, const float *b, int *ldb, int *info);
FBR_EXPORT void dsygst_(int *itype, const char *uplo, int *n, double *a, int *lda, const double *b, int *ldb,
                        int *info);
FBR_EXPORT void chegst_(int *itype, const char *uplo, int *n, float _Complex *a, int *lda, const float _Complex *b,
                        int *ldb, int *info);
FBR_EXPORT void zhegst_(int *itype, const char *uplo, int *n, double _Complex *a, int *lda, const double _Complex *b,
                        int *ldb, int *info);

/**
 * Generalized Eigenvalue - Hessenberg (4 operations)
 * GGHRD: Reduce to generalized Hessenberg form
 */

/**
 * Generalized Eigenvalue - QZ Algorithm (4 operations)
 * HGEQZ: Generalized Schur factorization via QZ algorithm
 */
FBR_EXPORT void shgeqz_(char *job, char *compq, char *compz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *t,
                        int *ldt, float *alphar, float *alphai, float *beta, float *q, int *ldq, float *z, int *ldz,
                        float *work, int *lwork, int *info);
FBR_EXPORT void dhgeqz_(char *job, char *compq, char *compz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *t,
                        int *ldt, double *alphar, double *alphai, double *beta, double *q, int *ldq, double *z,
                        int *ldz, double *work, int *lwork, int *info);
FBR_EXPORT void chgeqz_(char *job, char *compq, char *compz, int *n, int *ilo, int *ihi, float _Complex *h, int *ldh,
                        float _Complex *t, int *ldt, float _Complex *alpha, float _Complex *beta, float _Complex *q,
                        int *ldq, float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork,
                        int *info);
FBR_EXPORT void zhgeqz_(char *job, char *compq, char *compz, int *n, int *ilo, int *ihi, double _Complex *h, int *ldh,
                        double _Complex *t, int *ldt, double _Complex *alpha, double _Complex *beta, double _Complex *q,
                        int *ldq, double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork,
                        int *info);

/**
 * Generalized Eigenvalue - Reordering (24 operations)
 * Reorder Schur form blocks, compute condition numbers
 */

/**
 * Generalized SVD Preprocessing (6 operations)
 * GGSVP family: Legacy real GSVD preprocessing
 * GGSVP3 family: Current GSVD preprocessing
 */
FBR_EXPORT void sggsvp_(const char *jobu, const char *jobv, const char *jobq, const int *m, const int *p, const int *n,
                        float *a, const int *lda, float *b, const int *ldb, const float *tola, const float *tolb,
                        int *k, int *l, float *u, const int *ldu, float *v, const int *ldv, float *q, const int *ldq,
                        int *iwork, float *tau, float *work, int *info);
FBR_EXPORT void dggsvp_(const char *jobu, const char *jobv, const char *jobq, const int *m, const int *p, const int *n,
                        double *a, const int *lda, double *b, const int *ldb, const double *tola, const double *tolb,
                        int *k, int *l, double *u, const int *ldu, double *v, const int *ldv, double *q, const int *ldq,
                        int *iwork, double *tau, double *work, int *info);
FBR_EXPORT void sggsvp3_(char *jobu, char *jobv, char *jobq, int *m, int *p, int *n, float *a, int *lda, float *b,
                         int *ldb, float *tola, float *tolb, int *k, int *l, float *u, int *ldu, float *v, int *ldv,
                         float *q, int *ldq, int *iwork, float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void dggsvp3_(char *jobu, char *jobv, char *jobq, int *m, int *p, int *n, double *a, int *lda, double *b,
                         int *ldb, double *tola, double *tolb, int *k, int *l, double *u, int *ldu, double *v, int *ldv,
                         double *q, int *ldq, int *iwork, double *tau, double *work, int *lwork, int *info);
FBR_EXPORT void cggsvp3_(char *jobu, char *jobv, char *jobq, int *m, int *p, int *n, float _Complex *a, int *lda,
                         float _Complex *b, int *ldb, float *tola, float *tolb, int *k, int *l, float _Complex *u,
                         int *ldu, float _Complex *v, int *ldv, float _Complex *q, int *ldq, int *iwork, float *rwork,
                         float _Complex *tau, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void zggsvp3_(char *jobu, char *jobv, char *jobq, int *m, int *p, int *n, double _Complex *a, int *lda,
                         double _Complex *b, int *ldb, double *tola, double *tolb, int *k, int *l, double _Complex *u,
                         int *ldu, double _Complex *v, int *ldv, double _Complex *q, int *ldq, int *iwork,
                         double *rwork, double _Complex *tau, double _Complex *work, int *lwork, int *info);

#ifdef __cplusplus
}
#endif

#endif /* LAPACK_COMPUTATIONAL_REFERENCE_H */

