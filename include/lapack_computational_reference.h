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

#ifdef __cplusplus
extern "C" {
#endif

/**
 * Linear Equations - General Matrices (24 operations)
 * LU factorization and solvers
 */
/* TODO: Add 24 general matrix LU operation declarations */

/**
 * Linear Equations - General Banded (20 operations)
 * LU factorization for banded matrices
 */
/* TODO: Add 20 general banded LU operation declarations */

/**
 * Linear Equations - General Tridiagonal (16 operations)
 * LU factorization for tridiagonal matrices
 */
/* TODO: Add 16 general tridiagonal LU operation declarations */

/**
 * Linear Equations - Positive Definite (24 operations)
 * Cholesky factorization and solvers
 */
/* TODO: Add 24 positive definite Cholesky operation declarations */

/**
 * Linear Equations - Positive Definite Packed (24 operations)
 * Cholesky factorization for packed storage
 */
/* TODO: Add 24 positive definite packed Cholesky operation declarations */

/**
 * Linear Equations - Positive Definite Banded (20 operations)
 * Cholesky factorization for banded matrices
 */
/* TODO: Add 20 positive definite banded Cholesky operation declarations */

/**
 * Linear Equations - Positive Definite Tridiagonal (16 operations)
 * Cholesky factorization for tridiagonal matrices
 */
/* TODO: Add 16 positive definite tridiagonal Cholesky operation declarations */

/**
 * Linear Equations - Symmetric/Hermitian Indefinite (33 operations)
 * Bunch-Kaufman factorization for indefinite symmetric/Hermitian
 */
/* TODO: Add 33 symmetric/hermitian indefinite operation declarations */

/**
 * Linear Equations - Symmetric/Hermitian Indefinite Packed (37 operations)
 * Bunch-Kaufman for packed indefinite symmetric/Hermitian
 */
/* TODO: Add 37 packed indefinite operation declarations */

/**
 * Linear Equations - Symmetric/Hermitian Indefinite Banded (4 operations)
 * Bunch-Kaufman for banded indefinite
 */
/* TODO: Add 4 banded indefinite operation declarations */

/**
 * Linear Equations - Triangular (16 operations)
 * Inversion and solving for triangular systems
 */
/* TODO: Add 16 triangular operation declarations */

/**
 * Linear Equations - Triangular Packed (16 operations)
 * Packed storage triangular operations
 */
/* TODO: Add 16 triangular packed operation declarations */

/**
 * Linear Equations - Triangular Banded (12 operations)
 * Banded storage triangular operations
 */
/* TODO: Add 12 triangular banded operation declarations */

/**
 * QR Factorization (20 operations)
 * Householder reflector-based QR decomposition
 */
/* TODO: Add 20 QR factorization operation declarations */

/**
 * Generalized Hessenberg Reduction (4 operations)
 * Reduces a matrix pair to Hessenberg-triangular form.
 */
void sgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, float *a, int *lda, float *b, int *ldb,
             float *q, int *ldq, float *z, int *ldz, int *info);
void dgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, double *a, int *lda, double *b, int *ldb,
             double *q, int *ldq, double *z, int *ldz, int *info);
void cgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, float _Complex *a, int *lda,
             float _Complex *b, int *ldb, float _Complex *q, int *ldq, float _Complex *z, int *ldz, int *info);
void zgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, double _Complex *a, int *lda,
             double _Complex *b, int *ldb, double _Complex *q, int *ldq, double _Complex *z, int *ldz, int *info);

/**
 * Generalized Schur Reordering (4 operations)
 * Reorders 1x1 blocks in a generalized Schur form.
 */
void stgexc_(int *wantq, int *wantz, int *n, float *a, int *lda, float *b, int *ldb, float *q, int *ldq, float *z,
             int *ldz, int *ifst, int *ilst, float *work, int *lwork, int *info);
void dtgexc_(int *wantq, int *wantz, int *n, double *a, int *lda, double *b, int *ldb, double *q, int *ldq, double *z,
             int *ldz, int *ifst, int *ilst, double *work, int *lwork, int *info);
void ctgexc_(int *wantq, int *wantz, int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb,
             float _Complex *q, int *ldq, float _Complex *z, int *ldz, int *ifst, int *ilst, int *info);
void ztgexc_(int *wantq, int *wantz, int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb,
             double _Complex *q, int *ldq, double _Complex *z, int *ldz, int *ifst, int *ilst, int *info);

/**
 * Generalized Schur Selection and Condition Estimates (4 operations)
 * Counts selected eigenvalues and exposes simplified reciprocal estimates.
 */
void stgsen_(const int *ijob, const int *wantq, const int *wantz, const int *select, const int *n, float *s,
             const int *lds, float *t, const int *ldt, float *alphar, float *alphai, float *beta, float *q,
             const int *ldq, float *z, const int *ldz, int *m, float *pl, float *pr, float *dif, float *work,
             const int *lwork, int *iwork, const int *liwork, int *info);
void dtgsen_(const int *ijob, const int *wantq, const int *wantz, const int *select, const int *n, double *s,
             const int *lds, double *t, const int *ldt, double *alphar, double *alphai, double *beta, double *q,
             const int *ldq, double *z, const int *ldz, int *m, double *pl, double *pr, double *dif, double *work,
             const int *lwork, int *iwork, const int *liwork, int *info);
void ctgsen_(int *ijob, int *wantq, int *wantz, const int *select, int *n, float _Complex *a, int *lda,
             float _Complex *b, int *ldb, float _Complex *alpha, float *beta, float _Complex *q, int *ldq,
             float _Complex *z, int *ldz, int *m, float *pl, float *pr, float *dif, float _Complex *work, int *lwork,
             int *iwork, int *liwork, int *info);
void ztgsen_(int *ijob, int *wantq, int *wantz, const int *select, int *n, double _Complex *a, int *lda,
             double _Complex *b, int *ldb, double _Complex *alpha, double *beta, double _Complex *q, int *ldq,
             double _Complex *z, int *ldz, int *m, double *pl, double *pr, double *dif, double _Complex *work,
             int *lwork, int *iwork, int *liwork, int *info);

/**
 * Generalized Eigenvalue Condition Estimates (4 operations)
 * Returns simplified reciprocal estimates for selected generalized Schur pairs.
 */
void stgsna_(char *job, char *howmny, int *select, int *n, const float *a, int *lda, const float *b, int *ldb,
             const float *vl, int *ldvl, const float *vr, int *ldvr, float *s, float *dif, int *mm, int *m, float *work,
             int *lwork, int *iwork, int *info);
void dtgsna_(char *job, char *howmny, int *select, int *n, const double *a, int *lda, const double *b, int *ldb,
             const double *vl, int *ldvl, const double *vr, int *ldvr, double *s, double *dif, int *mm, int *m,
             double *work, int *lwork, int *iwork, int *info);
void ctgsna_(char *job, char *howmny, int *select, int *n, const float _Complex *a, int *lda, const float _Complex *b,
             int *ldb, const float _Complex *vl, int *ldvl, const float _Complex *vr, int *ldvr, float *s, float *dif,
             int *mm, int *m, float _Complex *work, int *lwork, int *iwork, int *info);
void ztgsna_(char *job, char *howmny, int *select, int *n, const double _Complex *a, int *lda, const double _Complex *b,
             int *ldb, const double _Complex *vl, int *ldvl, const double _Complex *vr, int *ldvr, double *s,
             double *dif, int *mm, int *m, double _Complex *work, int *lwork, int *iwork, int *info);

/**
 * Generalized Sylvester Equation Solvers (8 operations)
 * Solves simplified 1x1 coupled generalized Sylvester systems in worker and driver forms.
 */
void stgsy2_(char *trans, int *ijob, int *m, int *n, const float *a, int *lda, const float *b, int *ldb, float *c,
             int *ldc, const float *d, int *ldd, const float *e, int *lde, float *f, int *ldf, float *scale,
             float *rdsum, float *rdscal, int *iwork, int *pq, int *info);
void dtgsy2_(char *trans, int *ijob, int *m, int *n, const double *a, int *lda, const double *b, int *ldb, double *c,
             int *ldc, const double *d, int *ldd, const double *e, int *lde, double *f, int *ldf, double *scale,
             double *rdsum, double *rdscal, int *iwork, int *pq, int *info);
void ctgsy2_(char *trans, int *ijob, int *m, int *n, const float _Complex *a, int *lda, const float _Complex *b,
             int *ldb, float _Complex *c, int *ldc, const float _Complex *d, int *ldd, const float _Complex *e,
             int *lde, float _Complex *f, int *ldf, float *scale, float *rdsum, float *rdscal, int *iwork, int *pq,
             int *info);
void ztgsy2_(char *trans, int *ijob, int *m, int *n, const double _Complex *a, int *lda, const double _Complex *b,
             int *ldb, double _Complex *c, int *ldc, const double _Complex *d, int *ldd, const double _Complex *e,
             int *lde, double _Complex *f, int *ldf, double *scale, double *rdsum, double *rdscal, int *iwork, int *pq,
             int *info);
void stgsyl_(char *trans, int *ijob, int *m, int *n, const float *a, int *lda, const float *b, int *ldb, float *c,
             int *ldc, const float *d, int *ldd, const float *e, int *lde, float *f, int *ldf, float *scale, float *dif,
             float *work, int *lwork, int *iwork, int *info);
void dtgsyl_(char *trans, int *ijob, int *m, int *n, const double *a, int *lda, const double *b, int *ldb, double *c,
             int *ldc, const double *d, int *ldd, const double *e, int *lde, double *f, int *ldf, double *scale,
             double *dif, double *work, int *lwork, int *iwork, int *info);
void ctgsyl_(char *trans, int *ijob, int *m, int *n, const float _Complex *a, int *lda, const float _Complex *b,
             int *ldb, float _Complex *c, int *ldc, const float _Complex *d, int *ldd, const float _Complex *e,
             int *lde, float _Complex *f, int *ldf, float *scale, float *dif, float _Complex *work, int *lwork,
             int *iwork, int *info);
void ztgsyl_(char *trans, int *ijob, int *m, int *n, const double _Complex *a, int *lda, const double _Complex *b,
             int *ldb, double _Complex *c, int *ldc, const double _Complex *d, int *ldd, const double _Complex *e,
             int *lde, double _Complex *f, int *ldf, double *scale, double *dif, double _Complex *work, int *lwork,
             int *iwork, int *info);

/**
 * Generalized QR/RQ Factorization (8 operations)
 * Coupled factorizations used by GGLM/GGLSE drivers.
 */
void sggqrf_(int *n, int *m, int *p, float *a, int *lda, float *taua, float *b, int *ldb, float *taub, float *work,
             int *lwork, int *info);
void dggqrf_(int *n, int *m, int *p, double *a, int *lda, double *taua, double *b, int *ldb, double *taub, double *work,
             int *lwork, int *info);
void cggqrf_(int *n, int *m, int *p, float _Complex *a, int *lda, float _Complex *taua, float _Complex *b, int *ldb,
             float _Complex *taub, float _Complex *work, int *lwork, int *info);
void zggqrf_(int *n, int *m, int *p, double _Complex *a, int *lda, double _Complex *taua, double _Complex *b, int *ldb,
             double _Complex *taub, double _Complex *work, int *lwork, int *info);
void sggrqf_(int *m, int *p, int *n, float *a, int *lda, float *taua, float *b, int *ldb, float *taub, float *work,
             int *lwork, int *info);
void dggrqf_(int *m, int *p, int *n, double *a, int *lda, double *taua, double *b, int *ldb, double *taub, double *work,
             int *lwork, int *info);
void cggrqf_(int *m, int *p, int *n, float _Complex *a, int *lda, float _Complex *taua, float _Complex *b, int *ldb,
             float _Complex *taub, float _Complex *work, int *lwork, int *info);
void zggrqf_(int *m, int *p, int *n, double _Complex *a, int *lda, double _Complex *taua, double _Complex *b, int *ldb,
             double _Complex *taub, double _Complex *work, int *lwork, int *info);

/**
 * LQ Factorization (20 operations)
 * Householder reflector-based LQ decomposition
 */
void sgelq2_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *info);
void dgelq2_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *info);
void cgelq2_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work, int *info);
void zgelq2_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work, int *info);
void sgelqf_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
void dgelqf_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
void cgelqf_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work, int *lwork,
             int *info);
void zgelqf_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work, int *lwork,
             int *info);
void sorgl2_(int *m, int *n, int *k, float *a, int *lda, const float *tau, float *work, int *info);
void dorgl2_(int *m, int *n, int *k, double *a, int *lda, const double *tau, double *work, int *info);
void cungl2_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau, float _Complex *work,
             int *info);
void zungl2_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau, double _Complex *work,
             int *info);
void sorglq_(const int *m, const int *n, const int *k, float *a, const int *lda, const float *tau, float *work,
             const int *lwork, int *info);
void dorglq_(const int *m, const int *n, const int *k, double *a, const int *lda, const double *tau, double *work,
             const int *lwork, int *info);
void cunglq_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau, float _Complex *work,
             int *lwork, int *info);
void zunglq_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau, double _Complex *work,
             int *lwork, int *info);
void sormlq_(const char *side, const char *trans, const int *m, const int *n, const int *k, const float *a,
             const int *lda, const float *tau, float *c, const int *ldc, float *work, const int *lwork, int *info);
void dormlq_(const char *side, const char *trans, const int *m, const int *n, const int *k, const double *a,
             const int *lda, const double *tau, double *c, const int *ldc, double *work, const int *lwork, int *info);
void cunmlq_(char *side, char *trans, int *m, int *n, int *k, const float _Complex *a, int *lda,
             const float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
void zunmlq_(char *side, char *trans, int *m, int *n, int *k, const double _Complex *a, int *lda,
             const double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info);
/* TODO: Add remaining LQ factorization operation declarations */

/**
 * RQ Factorization (20 operations)
 * Householder reflector-based RQ decomposition
 */
void sgerq2_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *info);
void dgerq2_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *info);
void cgerq2_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work, int *info);
void zgerq2_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work, int *info);
void sgerqf_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
void dgerqf_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
void cgerqf_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work, int *lwork,
             int *info);
void zgerqf_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work, int *lwork,
             int *info);
void sorgr2_(int *m, int *n, int *k, float *a, int *lda, const float *tau, float *work, int *info);
void dorgr2_(int *m, int *n, int *k, double *a, int *lda, const double *tau, double *work, int *info);
void cungr2_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau, float _Complex *work,
             int *info);
void zungr2_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau, double _Complex *work,
             int *info);
void sorgrq_(int *m, int *n, int *k, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
void dorgrq_(int *m, int *n, int *k, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
void cungrq_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau, float _Complex *work,
             int *lwork, int *info);
void zungrq_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau, double _Complex *work,
             int *lwork, int *info);
void sormrq_(char *side, char *trans, int *m, int *n, int *k, float *a, int *lda, float *tau, float *c, int *ldc,
             float *work, int *lwork, int *info);
void dormrq_(char *side, char *trans, int *m, int *n, int *k, double *a, int *lda, double *tau, double *c, int *ldc,
             double *work, int *lwork, int *info);
void cunmrq_(char *side, char *trans, int *m, int *n, int *k, float _Complex *a, int *lda, float _Complex *tau,
             float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
void zunmrq_(char *side, char *trans, int *m, int *n, int *k, double _Complex *a, int *lda, double _Complex *tau,
             double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info);
/* TODO: Add remaining RQ factorization operation declarations */

/**
 * QL Factorization (20 operations)
 * Householder reflector-based QL decomposition
 */
/* TODO: Add 20 QL factorization operation declarations */

/**
 * RZ Factorization (12 operations)
 * RZ decomposition (trapezoidal to upper triangular)
 */
/* TODO: Add 12 RZ factorization operation declarations */

/**
 * Symmetric/Hermitian Eigenvalue - Reduction to Tridiagonal (6 operations)
 * SYTRD, HETRD: Householder reduction
 */
/* TODO: Add 6 tridiagonal reduction operation declarations */

/**
 * Symmetric/Hermitian Eigenvalue - Tridiagonal Solver (27 operations)
 * QR algorithm, divide-and-conquer, RRR algorithm
 */
void slaed0_(int *icompq, int *qsiz, int *n, float *d, float *e, float *q, int *ldq, float *qstore, int *ldqs,
             float *work, int *iwork, int *info);
void dlaed0_(int *icompq, int *qsiz, int *n, double *d, double *e, double *q, int *ldq, double *qstore, int *ldqs,
             double *work, int *iwork, int *info);
void slaed1_(int *n, float *d, float *q, int *ldq, int *indxq, float *rho, int *cutpnt, float *work, int *iwork,
             int *info);
void dlaed1_(int *n, double *d, double *q, int *ldq, int *indxq, double *rho, int *cutpnt, double *work, int *iwork,
             int *info);
void slaed2_(int *k, int *n, int *n1, float *d, float *q, int *ldq, int *indxq, float *rho, float *z, float *dlamda,
             float *w, float *q2, int *indx, int *indxc, int *indxp, int *coltyp, int *info);
void dlaed2_(int *k, int *n, int *n1, double *d, double *q, int *ldq, int *indxq, double *rho, double *z,
             double *dlamda, double *w, double *q2, int *indx, int *indxc, int *indxp, int *coltyp, int *info);
void slaed3_(int *k, int *n, int *n1, float *d, float *q, int *ldq, float *rho, float *dlamda, float *q2, int *indx,
             int *ctot, float *w, float *s, int *info);
void dlaed3_(int *k, int *n, int *n1, double *d, double *q, int *ldq, double *rho, double *dlamda, double *q2,
             int *indx, int *ctot, double *w, double *s, int *info);
void slaed4_(int *n, int *i, float *d, float *z, float *delta, float *rho, float *dlam, int *info);
void dlaed4_(int *n, int *i, double *d, double *z, double *delta, double *rho, double *dlam, int *info);
void slaed5_(int *i, float *d, float *z, float *delta, float *rho, float *dlam);
void dlaed5_(int *i, double *d, double *z, double *delta, double *rho, double *dlam);
void slaed6_(int *kniter, int *orgati, float *rho, float *d, float *z, float *finit, float *tau, int *info);
void dlaed6_(int *kniter, int *orgati, double *rho, double *d, double *z, double *finit, double *tau, int *info);
void slaed7_(int *icompq, int *n, int *qsiz, int *tlvls, int *curlvl, int *curpbm, float *d, float *q, int *ldq,
             int *indxq, float *rho, int *cutpnt, float *qstore, int *qptr, int *prmptr, int *perm, int *givptr,
             int *givcol, float *givnum, float *work, int *iwork, int *info);
void dlaed7_(int *icompq, int *n, int *qsiz, int *tlvls, int *curlvl, int *curpbm, double *d, double *q, int *ldq,
             int *indxq, double *rho, int *cutpnt, double *qstore, int *qptr, int *prmptr, int *perm, int *givptr,
             int *givcol, double *givnum, double *work, int *iwork, int *info);
void slaed8_(int *icompq, int *k, int *n, int *qsiz, float *d, float *q, int *ldq, int *indxq, float *rho, int *cutpnt,
             float *z, float *dlamda, float *q2, int *ldq2, float *w, int *perm, int *givptr, int *givcol,
             float *givnum, int *indxp, int *indx, int *info);
void dlaed8_(int *icompq, int *k, int *n, int *qsiz, double *d, double *q, int *ldq, int *indxq, double *rho,
             int *cutpnt, double *z, double *dlamda, double *q2, int *ldq2, double *w, int *perm, int *givptr,
             int *givcol, double *givnum, int *indxp, int *indx, int *info);
void slaed9_(int *k, int *kstart, int *kstop, int *n, float *d, float *q, int *ldq, float *rho, float *dlamda, float *w,
             float *s, int *lds, int *info);
void dlaed9_(int *k, int *kstart, int *kstop, int *n, double *d, double *q, int *ldq, double *rho, double *dlamda,
             double *w, double *s, int *lds, int *info);

/* TODO: Add remaining tridiagonal eigenvalue solver declarations */

/**
 * Non-Symmetric Eigenvalue - Hessenberg Reduction (20 operations)
 * GEHRD: Householder reduction to Hessenberg form
 */
void sgehd2_(int *n, int *ilo, int *ihi, float *A, int *lda, float *tau, float *work, int *info);
void dgehd2_(int *n, int *ilo, int *ihi, double *A, int *lda, double *tau, double *work, int *info);
void cgehd2_(int *n, int *ilo, int *ihi, float _Complex *A, int *lda, float _Complex *tau, float _Complex *work,
             int *info);
void zgehd2_(int *n, int *ilo, int *ihi, double _Complex *A, int *lda, double _Complex *tau, double _Complex *work,
             int *info);
void sorghr_(int *n, int *ilo, int *ihi, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
void dorghr_(int *n, int *ilo, int *ihi, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
void cunghr_(int *n, int *ilo, int *ihi, float _Complex *a, int *lda, const float _Complex *tau, float _Complex *work,
             int *lwork, int *info);
void zunghr_(int *n, int *ilo, int *ihi, double _Complex *a, int *lda, const double _Complex *tau,
             double _Complex *work, int *lwork, int *info);
void sormhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, float *a, int *lda, float *tau, float *c,
             int *ldc, float *work, int *lwork, int *info);
void dormhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, double *a, int *lda, double *tau, double *c,
             int *ldc, double *work, int *lwork, int *info);
void cunmhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, float _Complex *a, int *lda,
             float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
void zunmhr_(char *side, char *trans, int *m, int *n, int *ilo, int *ihi, double _Complex *a, int *lda,
             double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info);
void sgebd2_(int *m, int *n, float *a, int *lda, float *d, float *e, float *tauq, float *taup, float *work, int *info);
void dgebd2_(int *m, int *n, double *a, int *lda, double *d, double *e, double *tauq, double *taup, double *work,
             int *info);
void cgebd2_(int *m, int *n, float _Complex *a, int *lda, float *d, float *e, float _Complex *tauq,
             float _Complex *taup, float _Complex *work, int *info);
void zgebd2_(int *m, int *n, double _Complex *a, int *lda, double *d, double *e, double _Complex *tauq,
             double _Complex *taup, double _Complex *work, int *info);
void slabrd_(int *m, int *n, int *nb, float *a, int *lda, float *d, float *e, float *tauq, float *taup, float *x,
             int *ldx, float *y, int *ldy);
void dlabrd_(int *m, int *n, int *nb, double *a, int *lda, double *d, double *e, double *tauq, double *taup, double *x,
             int *ldx, double *y, int *ldy);
void clabrd_(int *m, int *n, int *nb, float _Complex *a, int *lda, float *d, float *e, float _Complex *tauq,
             float _Complex *taup, float _Complex *x, int *ldx, float _Complex *y, int *ldy);
void zlabrd_(int *m, int *n, int *nb, double _Complex *a, int *lda, double *d, double *e, double _Complex *tauq,
             double _Complex *taup, double _Complex *x, int *ldx, double _Complex *y, int *ldy);
void sorgbr_(const char *vect, const int *m, const int *n, const int *k, float *a, const int *lda, const float *tau,
             float *work, const int *lwork, int *info);
void dorgbr_(const char *vect, const int *m, const int *n, const int *k, double *a, const int *lda, const double *tau,
             double *work, const int *lwork, int *info);
void cungbr_(char *vect, int *m, int *n, int *k, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work,
             int *lwork, int *info);
void zungbr_(char *vect, int *m, int *n, int *k, double _Complex *a, int *lda, double _Complex *tau,
             double _Complex *work, int *lwork, int *info);
void sormbr_(char *vect, char *side, char *trans, int *m, int *n, int *k, float *a, int *lda, float *tau, float *c,
             int *ldc, float *work, int *lwork, int *info);
void dormbr_(char *vect, char *side, char *trans, int *m, int *n, int *k, double *a, int *lda, double *tau, double *c,
             int *ldc, double *work, int *lwork, int *info);
void cunmbr_(char *vect, char *side, char *trans, int *m, int *n, int *k, float _Complex *a, int *lda,
             float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
void zunmbr_(char *vect, char *side, char *trans, int *m, int *n, int *k, double _Complex *a, int *lda,
             double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info);
void sorgtr_(char *uplo, int *n, float *a, int *lda, const float *tau, float *work, int *lwork, int *info);
void dorgtr_(char *uplo, int *n, double *a, int *lda, const double *tau, double *work, int *lwork, int *info);
void cungtr_(char *uplo, int *n, float _Complex *a, int *lda, const float _Complex *tau, float _Complex *work,
             int *lwork, int *info);
void zungtr_(char *uplo, int *n, double _Complex *a, int *lda, const double _Complex *tau, double _Complex *work,
             int *lwork, int *info);

/**
 * Non-Symmetric Eigenvalue - Schur Form (12 operations)
 * HSEQR: QR algorithm for Schur factorization
 * TREVC: Eigenvector computation from Schur form
 */
void shseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *wr, float *wi, float *z,
             int *ldz, float *work, int *lwork, int *info);
void dhseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *wr, double *wi, double *z,
             int *ldz, double *work, int *lwork, int *info);
void chseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, float _Complex *h, int *ldh, float _Complex *w,
             float _Complex *z, int *ldz, float _Complex *work, int *lwork, int *info);
void zhseqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double _Complex *h, int *ldh, double _Complex *w,
             double _Complex *z, int *ldz, double _Complex *work, int *lwork, int *info);

/**
 * Non-Symmetric Eigenvalue - Balancing (8 operations)
 * GEBAL, GEBAK: Balance matrix and transform eigenvectors
 */
/* TODO: Add 8 eigenvalue balancing operation declarations */

/**
 * SVD Computational (10 operations)
 * LASD0-LASD4: Divide-and-conquer bidiagonal SVD stages
 */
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
void slarrf_(int *n, float *d, float *l, float *ld, int *clstrt, int *clend, float *w, float *wgap, float *werr,
             float *spdiam, float *clgap, float *pivmin, float *sigma, float *dplus, float *lplus, float *work,
             int *info);
void dlarrf_(int *n, double *d, double *l, double *ld, int *clstrt, int *clend, double *w, double *wgap, double *werr,
             double *spdiam, double *clgap, double *pivmin, double *sigma, double *dplus, double *lplus, double *work,
             int *info);

/**
 * Generalized Eigenvalue - Reduction (6 operations)
 * SYGST, HEGST: Reduce generalized eigenvalue to standard form
 */
/* TODO: Add 6 generalized eigenvalue reduction declarations */

/**
 * Generalized Eigenvalue - Hessenberg (4 operations)
 * GGHRD: Reduce to generalized Hessenberg form
 */
/* TODO: Add 4 generalized Hessenberg reduction declarations */

/**
 * Generalized Eigenvalue - QZ Algorithm (4 operations)
 * HGEQZ: Generalized Schur factorization via QZ algorithm
 */
/* TODO: Add 4 generalized QZ algorithm declarations */

/**
 * Generalized Eigenvalue - Reordering (24 operations)
 * Reorder Schur form blocks, compute condition numbers
 */
/* TODO: Add 24 Schur reordering operation declarations */

/**
 * Bidiagonal Reduction for SVD (20 operations)
 * GEBRD: Reduce general to bidiagonal form
 * ORGBR, UNGBR: Generate orthogonal/unitary matrices
 * ORMBR, UNMBR: Multiply by orthogonal/unitary matrices
 */
/* TODO: Add 20 bidiagonal reduction operation declarations */

#ifdef __cplusplus
}
#endif

#endif /* LAPACK_COMPUTATIONAL_REFERENCE_H */

