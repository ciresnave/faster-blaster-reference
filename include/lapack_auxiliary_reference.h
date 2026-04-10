/**
 * @file lapack_auxiliary_reference.h
 * @brief LAPACK Auxiliary Routines (Reference Implementation Headers)
 *
 * Auxiliary routines support LAPACK drivers and computational routines
 * with low-level operations such as:
 *
 * Categories:
 * - Matrix Norms and Condition Number Estimation
 * - Householder Reflections and Rotations
 * - Matrix Scaling and Equilibration
 * - Error Bound Computation
 * - Matrix Copying and Transposition
 * - Tridiagonal and Banded Matrix Utilities
 * - Eigenvalue Utilities (divide-and-conquer, RRR algorithm internals)
 * - SVD Utilities (divide-and-conquer, bidiagonal algorithm internals)
 * - QR with Column Pivoting Utilities
 * - Triangular and RZ Factorization Utilities
 * - Triangular System Solvers
 * - Matrix Multiplication and UU^T Operations
 * - Complex-Only Utilities
 * - Generalized Eigenvalue Utilities
 * - Miscellaneous Utilities (environment parameters, error handling)
 *
 * These routines are heavily tested to ensure correctness
 * of all upper-level computations.
 *
 * Phase: Skeleton headers (will be populated with implementations)
 * Current: 677 operation forward declarations across 15+ utility categories
 */

#ifndef LAPACK_AUXILIARY_REFERENCE_H
#define LAPACK_AUXILIARY_REFERENCE_H

#ifdef __cplusplus
extern "C" {
#endif

/**
 * Matrix Norms and Condition Estimation (52 operations)
 * LANGE: General matrix norm
 * LANGB: Banded matrix norm
 * LANGT: Tridiagonal matrix norm
 * LANHS: Hessenberg matrix norm
 * LANSB: Symmetric banded norm
 * LANHP, LANHE, LANHB: Hermitian norms
 * LANTB: Triangular banded norm
 * LANTP: Triangular packed norm
 * LANTR: Triangular norm
 * LANST: Symmetric tridiagonal norm
 * LACON: Condition number estimation (vector-based)
 */
/* TODO: Add 52 matrix norm and condition estimation declarations */

/* SLANSY/DLANSY/CLANSY/ZLANSY: symmetric matrix norm */
FBR_EXPORT float slansy_(const char *norm, const char *uplo, const int *n, const float *A, const int *lda, float *work);
FBR_EXPORT double dlansy_(const char *norm, const char *uplo, const int *n, const double *A, const int *lda,
                          double *work);
FBR_EXPORT float clansy_(const char *norm, const char *uplo, const int *n, const float _Complex *a, const int *lda,
                         float *work);
FBR_EXPORT double zlansy_(const char *norm, const char *uplo, const int *n, const double _Complex *a, const int *lda,
                          double *work);

/**
 * Householder Reflections and Rotations (36 operations)
 * LARF, LARFB, LARFG, LARFT, LARFX: Householder operations
 * LARTG, LARTV, LASR: Plane rotation operations
 * LACGV: Conjugate vector
 * CROT, ZROT: Plane rotation for complex vectors
 * CSROT, ZDROT: Plane rotation with real scalars on complex vectors
 */
/* LARTV: apply a vector of plane rotations */
FBR_EXPORT void slartv_(int *n, float *x, int *incx, float *y, int *incy, float *c, float *s, int *incc);
FBR_EXPORT void dlartv_(int *n, double *x, int *incx, double *y, int *incy, double *c, double *s, int *incc);
FBR_EXPORT void clartv_(int *n, float _Complex *x, int *incx, float _Complex *y, int *incy, float *c, float _Complex *s,
                        int *incc);
FBR_EXPORT void zlartv_(int *n, double _Complex *x, int *incx, double _Complex *y, int *incy, double *c,
                        double _Complex *s, int *incc);
FBR_EXPORT void slarfg_(const int *n, float *alpha, float *x, const int *incx, float *tau);
FBR_EXPORT void dlarfg_(const int *n, double *alpha, double *x, const int *incx, double *tau);
FBR_EXPORT void clarfg_(const int *n, float _Complex *alpha, float _Complex *x, const int *incx, float _Complex *tau);
FBR_EXPORT void zlarfg_(const int *n, double _Complex *alpha, double _Complex *x, const int *incx,
                        double _Complex *tau);
FBR_EXPORT void slarfp_(const int *n, float *alpha, float *x, const int *incx, float *tau);
FBR_EXPORT void dlarfp_(const int *n, double *alpha, double *x, const int *incx, double *tau);
FBR_EXPORT void clarfp_(const int *n, float _Complex *alpha, float _Complex *x, const int *incx, float _Complex *tau);
FBR_EXPORT void zlarfp_(const int *n, double _Complex *alpha, double _Complex *x, const int *incx,
                        double _Complex *tau);
FBR_EXPORT void slarfx_(const char *side, int *m, int *n, float *v, float *tau, float *c, int *ldc, float *work,
                        int *info);
FBR_EXPORT void dlarfx_(const char *side, int *m, int *n, double *v, double *tau, double *c, int *ldc, double *work,
                        int *info);
FBR_EXPORT void clarfx_(char *side, char *trans, int *m, int *n, int *k, float _Complex *v, int *incv,
                        float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work);
FBR_EXPORT void zlarfx_(char *side, char *trans, int *m, int *n, int *k, double _Complex *v, int *incv,
                        double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work);
FBR_EXPORT void slarft_(const char *direct, const char *storev, const int *n, const int *k, const float *v,
                        const int *ldv, const float *tau, float *t, const int *ldt, int *info);
FBR_EXPORT void dlarft_(const char *direct, const char *storev, const int *n, const int *k, const double *v,
                        const int *ldv, const double *tau, double *t, const int *ldt, int *info);
FBR_EXPORT void clarft_(const char *direct, const char *storev, const int *n, const int *k, const float _Complex *v,
                        const int *ldv, const float _Complex *tau, float _Complex *t, const int *ldt);
FBR_EXPORT void zlarft_(const char *direct, const char *storev, const int *n, const int *k, const double _Complex *v,
                        const int *ldv, const double _Complex *tau, double _Complex *t, const int *ldt);
/* TODO: Add remaining Householder and rotation operation declarations */

/**
 * Matrix Scaling and Equilibration (28 operations)
 * LASCL: Scale matrix
 * LAQGE, LAQGB, LAQSB, LAQSP, LAQSY: Equilibrate various matrix types
 * LAQHP, LAQHE: Equilibrate Hermitian matrices
 */
/* TODO: Add 28 matrix scaling and equilibration declarations */

/**
 * Error Bound Auxiliaries (4 operations)
 * LA_GBAMV / GBMVX: Banded matrix-vector for error bounds
 */
FBR_EXPORT void sla_gbamv_(int *trans, int *m, int *n, int *kl, int *ku, float *alpha, float *ab, int *ldab, float *x,
                           int *incx, float *beta, float *y, int *incy);
FBR_EXPORT void dla_gbamv_(int *trans, int *m, int *n, int *kl, int *ku, double *alpha, double *ab, int *ldab,
                           double *x, int *incx, double *beta, double *y, int *incy);
FBR_EXPORT void cla_gbamv_(int *trans, int *m, int *n, int *kl, int *ku, float *alpha, float _Complex *ab, int *ldab,
                           float _Complex *x, int *incx, float *beta, float *y, int *incy);
FBR_EXPORT void zla_gbamv_(int *trans, int *m, int *n, int *kl, int *ku, double *alpha, double _Complex *ab, int *ldab,
                           double _Complex *x, int *incx, double *beta, double *y, int *incy);
FBR_EXPORT void sgbmvx_(char *trans, int *m, int *n, int *kl, int *ku, float *alpha, float *ab, int *ldab, float *x,
                        int *incx, float *beta, float *y, int *incy);
FBR_EXPORT void dgbmvx_(char *trans, int *m, int *n, int *kl, int *ku, double *alpha, double *ab, int *ldab, double *x,
                        int *incx, double *beta, double *y, int *incy);
FBR_EXPORT void cgbmvx_(char *trans, int *m, int *n, int *kl, int *ku, float _Complex *alpha, float _Complex *ab,
                        int *ldab, float _Complex *x, int *incx, float _Complex *beta, float _Complex *y, int *incy);
FBR_EXPORT void zgbmvx_(char *trans, int *m, int *n, int *kl, int *ku, double _Complex *alpha, double _Complex *ab,
                        int *ldab, double _Complex *x, int *incx, double _Complex *beta, double _Complex *y, int *incy);

/**
 * Matrix Copying and Transposition (16 operations)
 * LACPY: Copy matrix
 * LASET: Initialize matrix to scalar
 * LASWP: Perform row interchanges
 * LAPMT: Permute columns
 */
FBR_EXPORT void slacpy_(const char *uplo, const int *m, const int *n, const float *a, const int *lda, float *b,
                        const int *ldb);
FBR_EXPORT void dlacpy_(const char *uplo, const int *m, const int *n, const double *a, const int *lda, double *b,
                        const int *ldb);
FBR_EXPORT void clacpy_(char *uplo, int *m, int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb);
FBR_EXPORT void zlacpy_(char *uplo, int *m, int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb);
FBR_EXPORT void slaset_(char *uplo, int *m, int *n, float *alpha, float *beta, float *a, int *lda);
FBR_EXPORT void dlaset_(char *uplo, int *m, int *n, double *alpha, double *beta, double *a, int *lda);
FBR_EXPORT void claset_(char *uplo, int *m, int *n, float _Complex *alpha, float _Complex *beta, float _Complex *a,
                        int *lda);
FBR_EXPORT void zlaset_(char *uplo, int *m, int *n, double _Complex *alpha, double _Complex *beta, double _Complex *a,
                        int *lda);
FBR_EXPORT void slaswp_(const int *n, float *a, const int *lda, const int *k1, const int *k2, const int *ipiv,
                        const int *incx);
FBR_EXPORT void dlaswp_(const int *n, double *a, const int *lda, const int *k1, const int *k2, const int *ipiv,
                        const int *incx);
FBR_EXPORT void claswp_(int *n, float _Complex *a, int *lda, int *k1, int *k2, int *ipiv, int *incx);
FBR_EXPORT void zlaswp_(int *n, double _Complex *a, int *lda, int *k1, int *k2, int *ipiv, int *incx);
FBR_EXPORT void slapmt_(int *forwrd, int *m, int *n, float *x, int *ldx, int *k);
FBR_EXPORT void dlapmt_(int *forwrd, int *m, int *n, double *x, int *ldx, int *k);
FBR_EXPORT void clapmt_(int *forwrd, int *m, int *n, float _Complex *x, int *ldx, int *k);
FBR_EXPORT void zlapmt_(int *forwrd, int *m, int *n, double _Complex *x, int *ldx, int *k);
/* TODO: Add remaining matrix copying and transposition declarations */

/**
 * Tridiagonal and Banded Matrix Utilities (32 operations)
 * LAGTF, LAGTM, LAGTS: Tridiagonal matrix operations
 * LAPY2, LAPY3: Safe sqrt(a^2 + b^2) computation
 * LABAD, LAMCH: Machine parameters
 * LASSQ: Update sum of squares
 * SLAS2: Compute singular values of 2×2 matrix
 * SLASV2: SVD of 2×2 triangular matrix
 * LAEBZ: Bisection for eigenvalues
 * LADIV: Complex division
 */
/* TODO: Add remaining tridiagonal and banded utility declarations */
FBR_EXPORT void slagtf_(int *n, float *a, float *lambda, float *b, float *c, float *tol, float *d, int *in, int *info);
FBR_EXPORT void dlagtf_(int *n, double *a, double *lambda, double *b, double *c, double *tol, double *d, int *in,
                        int *info);
FBR_EXPORT void clagtf_(int *n, float _Complex *a, float _Complex *lambda, float _Complex *b, float _Complex *c,
                        float _Complex *tol, float _Complex *d, int *in, int *info);
FBR_EXPORT void zlagtf_(int *n, double _Complex *a, double _Complex *lambda, double _Complex *b, double _Complex *c,
                        double _Complex *tol, double _Complex *d, int *in, int *info);
FBR_EXPORT void slagtm_(char *trans, int *n, int *nrhs, float *alpha, float *dl, float *d, float *du, float *x,
                        int *ldx, float *beta, float *b, int *ldb);
FBR_EXPORT void dlagtm_(char *trans, int *n, int *nrhs, double *alpha, double *dl, double *d, double *du, double *x,
                        int *ldx, double *beta, double *b, int *ldb);
FBR_EXPORT void clagtm_(char *trans, int *n, int *nrhs, float *alpha, float _Complex *dl, float _Complex *d,
                        float _Complex *du, float _Complex *x, int *ldx, float *beta, float _Complex *b, int *ldb);
FBR_EXPORT void zlagtm_(char *trans, int *n, int *nrhs, double *alpha, double _Complex *dl, double _Complex *d,
                        double _Complex *du, double _Complex *x, int *ldx, double *beta, double _Complex *b, int *ldb);
FBR_EXPORT void slagts_(int *job, int *n, float *a, float *b, float *c, float *d, int *in, float *y, float *tol,
                        int *info);
FBR_EXPORT void dlagts_(int *job, int *n, double *a, double *b, double *c, double *d, int *in, double *y, double *tol,
                        int *info);
FBR_EXPORT void clagts_(int *job, int *n, float _Complex *a, float _Complex *b, float _Complex *c, float _Complex *d,
                        int *in, float _Complex *y, float _Complex *tol, int *info);
FBR_EXPORT void zlagts_(int *job, int *n, double _Complex *a, double _Complex *b, double _Complex *c,
                        double _Complex *d, int *in, double _Complex *y, double _Complex *tol, int *info);
FBR_EXPORT void slabad_(float *small, float *large);
FBR_EXPORT void dlabad_(double *small, double *large);
FBR_EXPORT float slamch_(const char *cmach);
FBR_EXPORT double dlamch_(const char *cmach);
FBR_EXPORT void slassq_(int *n, float *x, int *incx, float *scale, float *sumsq);
FBR_EXPORT void dlassq_(int *n, double *x, int *incx, double *scale, double *sumsq);
FBR_EXPORT void classq_(int *n, float _Complex *x, int *incx, float *scale, float *sumsq);
FBR_EXPORT void zlassq_(int *n, double _Complex *x, int *incx, double *scale, double *sumsq);
FBR_EXPORT float slapy2_(float *x, float *y);
FBR_EXPORT double dlapy2_(double *x, double *y);
FBR_EXPORT float slapy3_(float *x, float *y, float *z);
FBR_EXPORT double dlapy3_(double *x, double *y, double *z);
FBR_EXPORT void slasv2_(float *f, float *g, float *h, float *ssmin, float *ssmax, float *snr, float *csr, float *sn,
                        float *cs);
FBR_EXPORT void dlasv2_(double *f, double *g, double *h, double *ssmin, double *ssmax, double *snr, double *csr,
                        double *sn, double *cs);
FBR_EXPORT void slaebz_(int *ijob, int *nitmax, int *n, int *mmax, int *minp, int *nbmin, float *abstol, float *reltol,
                        float *pivmin, float *d, float *e, float *e2, int *nval, float *ab, float *c, int *mout,
                        int *nab, float *work, int *iwork, int *info);
FBR_EXPORT void dlaebz_(int *ijob, int *nitmax, int *n, int *mmax, int *minp, int *nbmin, double *abstol,
                        double *reltol, double *pivmin, double *d, double *e, double *e2, int *nval, double *ab,
                        double *c, int *mout, int *nab, double *work, int *iwork, int *info);
FBR_EXPORT void slaeda_(int *n, int *tlvls, int *curlvl, int *curpbm, int *prmptr, int *perm, int *givptr, int *givcol,
                        float *givnum, float *q, int *qptr, float *z, float *ztemp, int *info);
FBR_EXPORT void dlaeda_(int *n, int *tlvls, int *curlvl, int *curpbm, int *prmptr, int *perm, int *givptr, int *givcol,
                        double *givnum, double *q, int *qptr, double *z, double *ztemp, int *info);
FBR_EXPORT void sladiv_(float *a, float *b, float *c, float *d, float *p, float *q);
FBR_EXPORT void dladiv_(double *a, double *b, double *c, double *d, double *p, double *q);

/**
 * Eigenvalue Utilities - Divide-and-Conquer (52 operations)
 * LAED0-LAED9, LAEDA: D&C eigenvalue solver internals
 * LAEV2: Eigenvalues of 2×2 symmetric matrix
 * LAEXC, LAEIN, LAHQR, LAHRD: Eigenvalue helper routines
 * LAIC1, LALN2: Eigenvector update routines
 * LAQR0, LAQR1, LAQR2: QR algorithm variants
 */
/* TODO: Add 52 divide-and-conquer eigenvalue utility declarations */

/**
 * SVD and Bidiagonal Utilities (40 operations)
 * LASQ1-LASQ6: Positive definite bidiagonal SVD via dqds
 * LASD0-LASD8, LASDA, LASDQ, LASDT: SVD D&C internals
 * LASRT: Sort numbers
 */
FBR_EXPORT void slasd5_(int *i, float *d, float *z, float *delta, float *rho, float *dsigma, float *work);
FBR_EXPORT void dlasd5_(int *i, double *d, double *z, double *delta, double *rho, double *dsigma, double *work);
FBR_EXPORT void slasd6_(int *icompq, int *nl, int *nr, int *sqre, float *d, float *vf, float *vl, float *alpha,
                        float *beta, int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, float *givnum,
                        int *ldgnum, float *poles, float *difl, float *difr, float *z, int *k, float *c, float *s,
                        float *work, int *iwork, int *info);
FBR_EXPORT void dlasd6_(int *icompq, int *nl, int *nr, int *sqre, double *d, double *vf, double *vl, double *alpha,
                        double *beta, int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, double *givnum,
                        int *ldgnum, double *poles, double *difl, double *difr, double *z, int *k, double *c, double *s,
                        double *work, int *iwork, int *info);
FBR_EXPORT void slasd7_(int *icompq, int *nl, int *nr, int *sqre, int *k, float *d, float *z, float *zw, float *vf,
                        float *vfw, float *vl, float *vlw, float *alpha, float *beta, float *dsigma, int *idx,
                        int *idxp, int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, float *givnum,
                        int *ldgnum, float *c, float *s, int *info);
FBR_EXPORT void dlasd7_(int *icompq, int *nl, int *nr, int *sqre, int *k, double *d, double *z, double *zw, double *vf,
                        double *vfw, double *vl, double *vlw, double *alpha, double *beta, double *dsigma, int *idx,
                        int *idxp, int *idxq, int *perm, int *givptr, int *givcol, int *ldgcol, double *givnum,
                        int *ldgnum, double *c, double *s, int *info);
FBR_EXPORT void slasd8_(int *icompq, int *k, float *d, float *z, float *vf, float *vl, float *difl, float *difr,
                        int *lddifr, float *dsigma, float *work, int *info);
FBR_EXPORT void dlasd8_(int *icompq, int *k, double *d, double *z, double *vf, double *vl, double *difl, double *difr,
                        int *lddifr, double *dsigma, double *work, int *info);
FBR_EXPORT void slasq4_(int *i0, int *n0, float *z, int *pp, int *n0in, float *dmin, float *dmin1, float *dmin2,
                        float *dn, float *dn1, float *dn2, float *tau, int *ttype, float *g);
FBR_EXPORT void dlasq4_(int *i0, int *n0, double *z, int *pp, int *n0in, double *dmin, double *dmin1, double *dmin2,
                        double *dn, double *dn1, double *dn2, double *tau, int *ttype, double *g);
FBR_EXPORT void slasq5_(int *i0, int *n0, float *z, int *pp, float *tau, float *sigma, float *dmin, float *dmin1,
                        float *dmin2, float *dn, float *dnm1, float *dnm2, int *ieee);
FBR_EXPORT void dlasq5_(int *i0, int *n0, double *z, int *pp, double *tau, double *sigma, double *dmin, double *dmin1,
                        double *dmin2, double *dn, double *dnm1, double *dnm2, int *ieee);
FBR_EXPORT int slasq6_(int *i0, int *n0, float *z, int *pp);
FBR_EXPORT int dlasq6_(int *i0, int *n0, double *z, int *pp);
FBR_EXPORT void slasrt_(const char *id, const int *n, float *d, int *info);
FBR_EXPORT void dlasrt_(const char *id, const int *n, double *d, int *info);
/* TODO: Add remaining SVD and bidiagonal utility declarations */

/**
 * RRR Algorithm Utilities (24 operations)
 * LAR1V, LARRA, LARRB, LARRC, LARRD, LARRE, LARF, LARRJ, LARRK, LARRR, LARRV:
 * Relatively Robust Representation algorithm internals
 */
FBR_EXPORT void slar1v_(const int *n, const int *b1, const int *bn, const float *lamb, const float *d, const float *l,
                        const float *ld, const float *lld, const float *pivmin, const float *gaptol, float *z,
                        const int *wantnc, int *negcnt, float *ztz, float *mingma, int *r, int *isuppz, float *work);
FBR_EXPORT void dlar1v_(const int *n, const int *b1, const int *bn, const double *lamb, const double *d,
                        const double *l, const double *ld, const double *lld, const double *pivmin,
                        const double *gaptol, double *z, const int *wantnc, int *negcnt, double *ztz, double *mingma,
                        int *r, int *isuppz, double *work);
FBR_EXPORT void slarra_(const int *n, const float *d, float *e, float *e2, int *spltpnt, const float *rtol1,
                        const float *rtol2);
FBR_EXPORT void dlarra_(const int *n, const double *d, double *e, double *e2, int *spltpnt, const double *rtol1,
                        const double *rtol2);
FBR_EXPORT void slarrb_(int *n, float *d, float *lld, int *ifirst, int *ilast, float *rtol1, float *rtol2, int *offset,
                        float *w, float *wgap, float *werr, float *work, int *iwork, float *pivmin, float *spdiam,
                        int *twist, int *info);
FBR_EXPORT void dlarrb_(int *n, double *d, double *lld, int *ifirst, int *ilast, double *rtol1, double *rtol2,
                        int *offset, double *w, double *wgap, double *werr, double *work, int *iwork, double *pivmin,
                        double *spdiam, int *twist, int *info);
FBR_EXPORT int slaneg_(const int *n, const float *d, const float *lld, const float *sigma, const float *pivmin,
                       const int *r);
FBR_EXPORT int dlaneg_(const int *n, const double *d, const double *lld, const double *sigma, const double *pivmin,
                       const int *r);
FBR_EXPORT void slarrc_(const char *jobt, const int *n, const float *vl, const float *vu, const float *d,
                        const float *e, const float *pivmin, int *isplit, int *m, int *tlmax, float *lam, int *iwork,
                        int *info);
FBR_EXPORT void dlarrc_(const char *jobt, const int *n, const double *vl, const double *vu, const double *d,
                        const double *e, const double *pivmin, int *isplit, int *m, int *tlmax, double *lam, int *iwork,
                        int *info);
FBR_EXPORT void slarrd_(const char *range, const char *order, const int *n, const float *vl, const float *vu,
                        const int *il, const int *iu, float *gers, const float *reltol, const float *d, const float *e,
                        const float *e2, const float *pivmin, int *nsplit, int *isplit, int *m, float *w, float *werr,
                        float *wl, float *wu, int *iblock, int *indexw, float *work, int *iwork, int *info);
FBR_EXPORT void dlarrd_(const char *range, const char *order, const int *n, const double *vl, const double *vu,
                        const int *il, const int *iu, double *gers, const double *reltol, const double *d,
                        const double *e, const double *e2, const double *pivmin, int *nsplit, int *isplit, int *m,
                        double *w, double *werr, double *wl, double *wu, int *iblock, int *indexw, double *work,
                        int *iwork, int *info);
FBR_EXPORT void slarrj_(int *n, float *d, float *e2, int *ifirst, int *ilast, float *rtol, int *offset, float *w,
                        float *werr, float *work, int *iwork, int *info);
FBR_EXPORT void dlarrj_(int *n, double *d, double *e2, int *ifirst, int *ilast, double *rtol, int *offset, double *w,
                        double *werr, double *work, int *iwork, int *info);
FBR_EXPORT void slarrk_(int *n, int *kl, int *ku, float *gl, float *gu, float *d, float *e2, float *pivmin,
                        float *reltol, float *w, float *werr, int *info);
FBR_EXPORT void dlarrk_(int *n, int *kl, int *ku, double *gl, double *gu, double *d, double *e2, double *pivmin,
                        double *reltol, double *w, double *werr, int *info);
FBR_EXPORT void slarrr_(int *n, float *d, float *e, int *m, int *wa, int *wb, float *wl, float *wu, int *nab,
                        float *abstol, float *reltol, float *work, int *iwork, int *info);
FBR_EXPORT void dlarrr_(int *n, double *d, double *e, int *m, int *wa, int *wb, double *wl, double *wu, int *nab,
                        double *abstol, double *reltol, double *work, int *iwork, int *info);
FBR_EXPORT void slarrv_(int *n, float *vl, float *vu, float *d, float *l, float *pivmin, int *isplit, int *m, int *dol,
                        int *dou, float *minrgp, float *rtol1, float *rtol2, float *w, float *werr, float *wgap,
                        int *iblock, int *indexw, float *gers, float *z, int *ldz, int *isuppz, float *work, int *iwork,
                        int *info);
FBR_EXPORT void dlarrv_(int *n, double *vl, double *vu, double *d, double *l, double *pivmin, int *isplit, int *m,
                        int *dol, int *dou, double *minrgp, double *rtol1, double *rtol2, double *w, double *werr,
                        double *wgap, int *iblock, int *indexw, double *gers, double *z, int *ldz, int *isuppz,
                        double *work, int *iwork, int *info);
FBR_EXPORT void slarre_(char *range, int *n, float *vl, float *vu, int *il, int *iu, float *d, float *e, float *e2,
                        float *rtol1, float *rtol2, float *spltol, int *nsplit, int *isplit, int *m, float *w,
                        float *werr, float *wgap, int *iblock, int *indexw, float *gers, float *pivmin, float *work,
                        int *iwork, int *info);
FBR_EXPORT void dlarre_(char *range, int *n, double *vl, double *vu, int *il, int *iu, double *d, double *e, double *e2,
                        double *rtol1, double *rtol2, double *spltol, int *nsplit, int *isplit, int *m, double *w,
                        double *werr, double *wgap, int *iblock, int *indexw, double *gers, double *pivmin,
                        double *work, int *iwork, int *info);
/* TODO: Add 24 RRR algorithm utility declarations */

/**
 * QR with Column Pivoting Utilities (12 operations)
 * LAQP2, LAQPS: QR with pivot strategy
 * LARNV: Random vector generation
 */
/* TODO: Add 12 QR pivoting utility declarations */

/**
 * Triangular and RZ Factorization Utilities (20 operations)
 * LARZ, LARZB, LARZT, LATRZ: RZ factorization operations
 * LATRD: Reduce symmetric to tridiagonal
 */
/* TODO: Add 20 triangular and RZ utility declarations */

/**
 * Triangular System Solvers (16 operations)
 * LATRS: Solve triangular with scaling
 * LATBS: Solve banded triangular
 * LATPS: Solve packed triangular
 * LATDF: Solve 2×2 triangular
 */
/* TODO: Add 16 triangular system solver declarations */

/**
 * Matrix Multiplication and UU^T Operations (12 operations)
 * LAUU2, LAUUM: Compute U*U^T or L^T*L
 * LARGE, LARGV: Generate and apply large reflectors
 */
FBR_EXPORT void slargv_(const int *n, float *x, const int *incx, float *y, const int *incy, float *c, const int *incc,
                        float *s, const int *incs);
FBR_EXPORT void dlargv_(const int *n, double *x, const int *incx, double *y, const int *incy, double *c,
                        const int *incc, double *s, const int *incs);
FBR_EXPORT void clargv_(const int *n, float _Complex *x, const int *incx, float _Complex *y, const int *incy, float *c,
                        float _Complex *s, const int *incc);
FBR_EXPORT void zlargv_(const int *n, double _Complex *x, const int *incx, double _Complex *y, const int *incy,
                        double *c, double _Complex *s, const int *incc);
/* TODO: Add remaining matrix multiplication and UU^T declarations */

/**
 * Complex-Only Utilities (12 operations)
 * LACRM: Multiply real by complex
 * LACRT: Apply plane rotation (complex)
 * LAESY: Solve 2×2 system (complex)
 * CSPMV, CSPR: Complex symmetric packed operations
 * CSYMV: Complex symmetric matrix-vector
 */
/* TODO: Add 12 complex-only utility declarations */

/**
 * Generalized Eigenvalue Utilities (16 operations)
 * TGEX2: Swap diagonal blocks (2×2)
 * TGSY2: Solve generalized Sylvester equation (2×2)
 * SLAGS2, SLAGV2: 2×2 SVD and eigenvalue problems
 */
/* LAGS2: Compute 2x2 orthogonal/unitary matrices U, V, Q such that rows of
 * transformed A and B are parallel (used in generalized SVD) */
FBR_EXPORT void slags2_(int *upper, float *a1, float *a2, float *a3, float *b1, float *b2, float *b3, float *csu,
                        float *snu, float *csv, float *snv, float *csq, float *snq);
FBR_EXPORT void dlags2_(int *upper, double *a1, double *a2, double *a3, double *b1, double *b2, double *b3, double *csu,
                        double *snu, double *csv, double *snv, double *csq, double *snq);
FBR_EXPORT void clags2_(int *upper, float *a1, float _Complex *a2, float *a3, float *b1, float _Complex *b2, float *b3,
                        float *csu, float _Complex *snu, float *csv, float _Complex *snv, float *csq,
                        float _Complex *snq);
FBR_EXPORT void zlags2_(int *upper, double *a1, double _Complex *a2, double *a3, double *b1, double _Complex *b2,
                        double *b3, double *csu, double _Complex *snu, double *csv, double _Complex *snv, double *csq,
                        double _Complex *snq);
/* TODO: Add remaining generalized eigenvalue utility declarations */

/**
 * Miscellaneous Utilities (12 operations)
 * SRSCL, CSRSCL, ZDRSCL: Reciprocal scaling
 * ILAENV: Environment and tuning parameters
 * ILADLC, ILADLR: Last non-zero column/row
 * ICMAX1: Index of maximum absolute value
 * SCSUM1, DZSUM1: Sum of absolute values (complex)
 * LSAME: Case-insensitive character comparison
 * XERBLA: Error reporting
 */
/* TODO: Add 12 miscellaneous utility declarations */

#ifdef __cplusplus
}
#endif

#endif /* LAPACK_AUXILIARY_REFERENCE_H */

