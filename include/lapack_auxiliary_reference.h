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
FBR_EXPORT float slantb_(const char *norm, const char *uplo, const char *diag, const int *n, const int *k,
                         const float *ab, const int *ldab, float *work);
FBR_EXPORT double dlantb_(const char *norm, const char *uplo, const char *diag, const int *n, const int *k,
                          const double *ab, const int *ldab, double *work);
FBR_EXPORT float clantb_(const char *norm, const char *uplo, const char *diag, const int *n, const int *k,
                         const float _Complex *ab, const int *ldab, float *rwork);
FBR_EXPORT double zlantb_(const char *norm, const char *uplo, const char *diag, const int *n, const int *k,
                          const double _Complex *ab, const int *ldab, double *rwork);
FBR_EXPORT float slantd_(char *norm, int *n, float *d);
FBR_EXPORT double dlantd_(char *norm, int *n, double *d);
FBR_EXPORT float slangb_(const char *norm, const int *n, const int *kl, const int *ku, const float *ab, const int *ldab,
                         float *work);
FBR_EXPORT double dlangb_(const char *norm, const int *n, const int *kl, const int *ku, const double *ab,
                          const int *ldab, double *work);
FBR_EXPORT float slancb_(char *norm, int *n, int *kl, int *ku, float *ab, int *ldab, float *work);
FBR_EXPORT double dlancb_(char *norm, int *n, int *kl, int *ku, double *ab, int *ldab, double *work);
FBR_EXPORT float slannb_(char *norm, int *n, int *k, float *ab, int *ldab, float *work);
FBR_EXPORT double dlannb_(char *norm, int *n, int *k, double *ab, int *ldab, double *work);
FBR_EXPORT float clangb_(const char *norm, const int *n, const int *kl, const int *ku, const float _Complex *ab,
                         const int *ldab, float *rwork);
FBR_EXPORT double zlangb_(const char *norm, const int *n, const int *kl, const int *ku, const double _Complex *ab,
                          const int *ldab, double *rwork);
FBR_EXPORT float clannb_(char *norm, int *n, int *kd, float *ab, int *ldab, float *work);
FBR_EXPORT double zlannb_(const char *norm, const int *n, const int *k, const double _Complex *ab, const int *ldab,
                          const double *work);
FBR_EXPORT float slangt_(char *norm, int *n, float *dl, float *d, float *du);
FBR_EXPORT double dlangt_(char *norm, int *n, double *dl, double *d, double *du);
FBR_EXPORT float clangt_(char *norm, int *n, float _Complex *dl, float _Complex *d, float _Complex *du);
FBR_EXPORT double zlangt_(char *norm, int *n, double _Complex *dl, double _Complex *d, double _Complex *du);
FBR_EXPORT float slanth_(char *norm, int *n, float *a, int *lda, float *work);
FBR_EXPORT double dlanth_(char *norm, int *n, double *a, int *lda, double *work);
FBR_EXPORT float slantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n,
                         const float *a, const int *lda, float *work);
FBR_EXPORT double dlantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n,
                          const double *a, const int *lda, double *work);
FBR_EXPORT float clantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n,
                         const float _Complex *a, const int *lda, float *work);
FBR_EXPORT double zlantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n,
                          const double _Complex *a, const int *lda, double *work);
FBR_EXPORT float slansb_(char *norm, char *uplo, int *n, int *k, float *ab, int *ldab, float *work);
FBR_EXPORT double dlansb_(char *norm, char *uplo, int *n, int *k, double *ab, int *ldab, double *work);
FBR_EXPORT float clansb_(char *norm, char *uplo, int *n, int *k, float _Complex *ab, int *ldab, float *work);
FBR_EXPORT double zlansb_(char *norm, char *uplo, int *n, int *k, double _Complex *ab, int *ldab, double *work);
FBR_EXPORT float slanhe_(char *norm, char *uplo, int *n, float *a, int *lda, float *work);
FBR_EXPORT double dlanhe_(char *norm, char *uplo, int *n, double *a, int *lda, double *work);
FBR_EXPORT float clanhe_(const char *norm, const char *uplo, const int *n, const float _Complex *a, const int *lda,
                         float *work);
FBR_EXPORT double zlanhe_(const char *norm, const char *uplo, const int *n, const double _Complex *a, const int *lda,
                          double *work);
FBR_EXPORT float clanhb_(const char *norm, const char *uplo, const int *n, const int *k, const float _Complex *ab,
                         const int *ldab, float *work);
FBR_EXPORT double zlanhb_(const char *norm, const char *uplo, const int *n, const int *k, const double _Complex *ab,
                          const int *ldab, double *work);
FBR_EXPORT float clanhp_(char *norm, char *uplo, int *n, float _Complex *ap, float *work);
FBR_EXPORT double zlanhp_(char *norm, char *uplo, int *n, double _Complex *ap, double *work);
FBR_EXPORT float slantp_(char *norm, char *uplo, char *diag, int *n, float *ap, float *work);
FBR_EXPORT double dlantp_(char *norm, char *uplo, char *diag, int *n, double *ap, double *work);
FBR_EXPORT float clantp_(char *norm, char *uplo, char *diag, int *n, float _Complex *ap, float *rwork);
FBR_EXPORT double zlantp_(char *norm, char *uplo, char *diag, int *n, double _Complex *ap, double *rwork);
FBR_EXPORT float slanst_(char *norm, int *n, float *d, float *e);
FBR_EXPORT double dlanst_(char *norm, int *n, double *d, double *e);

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
FBR_EXPORT void slasr_(const char *side, const char *pivot, const char *direct, const int *m, const int *n,
                       const float *c, const float *s, float *a, const int *lda);
FBR_EXPORT void dlasr_(const char *side, const char *pivot, const char *direct, const int *m, const int *n,
                       const double *c, const double *s, double *a, const int *lda);
FBR_EXPORT void clasr_(char *side, char *pivot, char *direct, int *m, int *n, float *c, float *s, float _Complex *a,
                       int *lda);
FBR_EXPORT void zlasr_(char *side, char *pivot, char *direct, int *m, int *n, double *c, double *s, double _Complex *a,
                       int *lda);
FBR_EXPORT void clacgv_(int *n, float _Complex *x, int *incx);
FBR_EXPORT void zlacgv_(int *n, double _Complex *x, int *incx);
FBR_EXPORT void slas2_(float *a, float *b, float *c, float *rt1, float *rt2);
FBR_EXPORT void dlas2_(double *a, double *b, double *c, double *rt1, double *rt2);
FBR_EXPORT void slar2v_(int *n, float *x, int *incx, float *y, int *incy, float *c, float *s, int *incc);
FBR_EXPORT void dlar2v_(int *n, double *x, int *incx, double *y, int *incy, double *c, double *s, int *incc);
FBR_EXPORT void slarf_(const char *side, const int *m, const int *n, const float *v, const int *incv, const float *tau,
                       float *c, const int *ldc, float *work);
FBR_EXPORT void dlarf_(const char *side, const int *m, const int *n, const double *v, const int *incv,
                       const double *tau, double *c, const int *ldc, double *work);
FBR_EXPORT void clarf_(char *side, char *trans, int *m, int *n, float _Complex *v, int *incv, float _Complex *tau,
                       float _Complex *c, int *ldc);
FBR_EXPORT void zlarf_(char *side, char *trans, int *m, int *n, double _Complex *v, int *incv, double _Complex *tau,
                       double _Complex *c, int *ldc);
FBR_EXPORT void slarfb_(const char *side, const char *trans, const char *direct, const char *storev, const int *m,
                        const int *n, const int *k, const float *v, const int *ldv, const float *t, const int *ldt,
                        float *c, const int *ldc, float *work, const int *ldwork);
FBR_EXPORT void dlarfb_(const char *side, const char *trans, const char *direct, const char *storev, const int *m,
                        const int *n, const int *k, const double *v, const int *ldv, const double *t, const int *ldt,
                        double *c, const int *ldc, double *work, const int *ldwork);
FBR_EXPORT void clarfb_(const char *side, const char *trans, const char *direct, const char *storev, const int *m,
                        const int *n, const int *k, const float _Complex *v, const int *ldv, const float _Complex *t,
                        const int *ldt, float _Complex *c, const int *ldc, float _Complex *work, const int *ldwork);
FBR_EXPORT void zlarfb_(const char *side, const char *trans, const char *direct, const char *storev, const int *m,
                        const int *n, const int *k, const double _Complex *v, const int *ldv, const double _Complex *t,
                        const int *ldt, double _Complex *c, const int *ldc, double _Complex *work, const int *ldwork);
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
FBR_EXPORT void slartg_(const float *f, const float *g, float *cs, float *sn, float *r);
FBR_EXPORT void dlartg_(const double *f, const double *g, double *cs, double *sn, double *r);
FBR_EXPORT void clartg_(const float _Complex *f, const float _Complex *g, float *cs, float _Complex *sn,
                        float _Complex *r);
FBR_EXPORT void zlartg_(const double _Complex *f, const double _Complex *g, double *cs, double _Complex *sn,
                        double _Complex *r);
/* TODO: Add remaining Householder and rotation operation declarations */

/**
 * 1-Norm Estimation Utilities (8 operations)
 * LACON/LACN2: Reverse-communication 1-norm estimators
 */
FBR_EXPORT void slacon_(int *n, float *v, float *x, float *est, int *kase);
FBR_EXPORT void dlacon_(int *n, double *v, double *x, double *est, int *kase);
FBR_EXPORT void clacon_(int *n, float _Complex *v, float _Complex *x, float *est, int *kase);
FBR_EXPORT void zlacon_(int *n, double _Complex *v, double _Complex *x, double *est, int *kase);
FBR_EXPORT void slacn2_(int *n, float *v, float *x, int *isgn, float *est, int *kase, int *isave);
FBR_EXPORT void dlacn2_(int *n, double *v, double *x, int *isgn, double *est, int *kase, int *isave);
FBR_EXPORT void clacn2_(int *n, float _Complex *v, float _Complex *x, float *est, int *kase, int *isave);
FBR_EXPORT void zlacn2_(int *n, double _Complex *v, double _Complex *x, double *est, int *kase, int *isave);

/* 2-Norm Condition Estimation */
FBR_EXPORT void scon2_(int *n, float *a, int *lda, float *anorm, float *rcond, int *info);
FBR_EXPORT void dcon2_(int *n, double *a, int *lda, double *anorm, double *rcond, int *info);
FBR_EXPORT void ccon2_(int *n, float _Complex *a, int *lda, float *anorm, float *rcond, int *info);
FBR_EXPORT void zcon2_(int *n, double _Complex *a, int *lda, double *anorm, double *rcond, int *info);

/* Infinity-Norm Condition Estimation */
FBR_EXPORT void scon3_(int *n, float *a, int *lda, float *anorm, float *rcond, int *info);
FBR_EXPORT void dcon3_(int *n, double *a, int *lda, double *anorm, double *rcond, int *info);
FBR_EXPORT void ccon3_(int *n, float _Complex *a, int *lda, float *anorm, float *rcond, int *info);
FBR_EXPORT void zcon3_(int *n, double _Complex *a, int *lda, double *anorm, double *rcond, int *info);

/* Reciprocal Condition Estimators */
FBR_EXPORT void srcond_(int *n, float *a, int *lda, float *anorm, float *rcond, int *info);
FBR_EXPORT void drcond_(int *n, double *a, int *lda, double *anorm, double *rcond, int *info);
FBR_EXPORT void crcond_(char *norm, int *n, float *a, int *lda, float *anorm, float *rcond, int *info);
FBR_EXPORT void zrcond_(int *n, double *a, int *lda, double *anorm, double *rcond, int *info);
FBR_EXPORT void cpcon_(char *uplo, int *n, float *ap, int *ipiv, float *anorm, float *rcond, float *work, int *info);
FBR_EXPORT void zpcon_(const char *uplo, const int *n, double _Complex *ap, const int *ipiv, const double *anorm,
                       double *rcond, const double _Complex *work, const double *rwork, int *info);

/* Perturbation Helpers */
FBR_EXPORT void spertb_(int *n, float *d, float *e, float *sep, float *bound);
FBR_EXPORT void dpertb_(int *n, double *d, double *e, double *sep, double *bound);
FBR_EXPORT void cpertb_(int *n, float _Complex *a, int *lda, float *pertval);
FBR_EXPORT void zpertb_(const int *m, const int *n, double *a, const int *lda, const double *pert);

/* Miscellaneous Base Helpers */
FBR_EXPORT void sbase_(float *x, int *ibase, float *fbase);
FBR_EXPORT double dbase_(void);
FBR_EXPORT float cbase_(void);
FBR_EXPORT void zbase_(int *n, double *a, int *lda, int *info);

/* Pivot Helpers */
FBR_EXPORT void spivot_(int *n, float *a, int *lda, int *ipiv);
FBR_EXPORT void dpivot_(int *n, double *a, int *lda, int *ipiv);
FBR_EXPORT void cpivot_(char *direct, char *pivoting, int *m, int *n, float *a, int *lda, int *ipiv);
FBR_EXPORT void zpivot_(const int *n, double *a, const int *lda, const int *ipiv);

/* Pivot Structure Helpers */
FBR_EXPORT void spivstr_(int *n, int *ipiv, int *perm, int *num_swaps);
FBR_EXPORT void dpivstr_(int *n, int *ipiv, int *perm, int *num_swaps);
FBR_EXPORT void cpivstr_(const int *n, const int *ipiv, int *perm, int *num_swaps);
FBR_EXPORT void zpivstr_(int *n, int *ipiv, int *perm, int *num_swaps);

/* Constant Helpers */
FBR_EXPORT void sconst_(int *n, float *val, float *a, int *lda);
FBR_EXPORT void dconst_(int *n, double *val, double *a, int *lda);
FBR_EXPORT float_complex cconst_ref(char name);
FBR_EXPORT void zconst_(int *m, int *n, double *alpha_re, double *alpha_im, double *a, int *lda);

/* Tolerance Helpers */
FBR_EXPORT void stol_(float *a, float *eps, float *tol);
FBR_EXPORT void dtol_(double *a, double *eps, double *tol);
FBR_EXPORT void ctol_(float *a_re, float *a_im, float *eps, float *tol);
FBR_EXPORT void ztol_(double *a_re, double *a_im, double *eps, double *tol);
FBR_EXPORT void stoleq_(float *a, float *b, float *eps, int *result);
FBR_EXPORT void dtoleq_(double *a, double *b, double *eps, int *result);
FBR_EXPORT void ctoleq_(float *a_re, float *a_im, float *b_re, float *b_im, float *eps, int *result);
FBR_EXPORT void ztoleq_(double *a_re, double *a_im, double *b_re, double *b_im, double *eps, int *result);

/* Test Matrix Parameter Helpers */
FBR_EXPORT float_complex clarnd_(int *idist, int *iseed);
FBR_EXPORT double_complex zlarnd_(int *idist, int *iseed);
FBR_EXPORT float slaran_(int *iseed);
FBR_EXPORT double dlaran_(int *iseed);
FBR_EXPORT void slaruv_(int *iseed, int *n, float *x);
FBR_EXPORT void dlaruv_(int *iseed, int *n, double *x);
FBR_EXPORT float slarnd_(int *idist, int *iseed);
FBR_EXPORT double dlarnd_(int *idist, int *iseed);
FBR_EXPORT void slakf2_(int *m, int *n, float *a, int *lda, float *b, float *d, float *e, float *z, int *ldz);
FBR_EXPORT void dlakf2_(int *m, int *n, double *a, int *lda, double *b, double *d, double *e, double *z, int *ldz);
FBR_EXPORT void slakz_(int *n, float *d, float *e, int *k, float *z, float *w, float *lambd, float *lam);
FBR_EXPORT void dlakz_(int *n, double *d, double *z, int *k, double *rho, double *dlamda, double *w);
FBR_EXPORT void slatb4_(char *path, int *imat, int *m, int *n, char *type, int *kl, int *ku, float *anorm, int *mode,
                        float *cndnum, char *dist);
FBR_EXPORT void dlatb4_(char *path, int *imat, int *m, int *n, char *type, int *kl, int *ku, double *anorm, int *mode,
                        double *cndnum, char *dist);
FBR_EXPORT void slatb5_(char *path, int *imat, int *n, char *type, int *kl, int *ku, float *anorm, int *mode,
                        float *cndnum, char *dist);
FBR_EXPORT void dlatb5_(char *path, int *imat, int *n, char *type, int *kl, int *ku, double *anorm, int *mode,
                        double *cndnum, char *dist);

/* Iterative Refinement Precision Estimators */
FBR_EXPORT void sprec_(float *anorm, float *bnorm, float *xnorm, float *prec);
FBR_EXPORT void dprec_(double *anorm, double *bnorm, double *xnorm, double *prec);
FBR_EXPORT void cprec_(const float *anorm, const float *bnorm, const float *xnorm, float *prec);
FBR_EXPORT void zprec_(const double *anorm, const double *bnorm, const double *xnorm, double *prec);

/* Growth Estimators */
FBR_EXPORT void sgrow_(int *n, float *a, int *lda, float *afb, int *ldafb, int *ipiv, float *grow);
FBR_EXPORT void dgrow_(int *n, double *a, int *lda, double *afb, int *ldafb, int *ipiv, double *grow);
FBR_EXPORT void cgrow_(const int *n, const float *a, const int *lda, const float *afb, const int *ldafb,
                       const int *ipiv, float *grow);
FBR_EXPORT void zgrow_(const int *n, const double *a, const int *lda, const double *afb, const int *ldafb,
                       const int *ipiv, double *grow);

/* Growth Factor Estimators */
FBR_EXPORT void sgrowf_(int *n, float *x, int *incx, float *y, int *incy, float *growth);
FBR_EXPORT void dgrowf_(int *n, double *x, int *incx, double *y, int *incy, double *growth);
FBR_EXPORT void cgrowf_(int *m, int *n, float *a, int *lda, float *u, int *ldu, float *grow, int *info);
FBR_EXPORT void zgrowf_(int *m, int *n, double *a, int *lda, double *u, int *ldu, double *grow, int *info);

/* Determinant Normalization Helpers */
FBR_EXPORT void sdetnrm_(float *det, float *base, int *exp);
FBR_EXPORT void ddetnrm_(double *det, double *base, int *exp);
FBR_EXPORT void cdetnrm_(const int *n, const float *a, const int *lda, float *det);
FBR_EXPORT void zdetnrm_(const int *n, const double *a, const int *lda, double *det);

/**
 * Matrix Scaling and Equilibration (28 operations)
 * LASCL: Scale matrix
 * LAQGE, LAQGB, LAQSB, LAQSP, LAQSY: Equilibrate various matrix types
 * LAQHP, LAQHE: Equilibrate Hermitian matrices
 */
FBR_EXPORT void slascl_(const char *type, const int *kl, const int *ku, const float *cfrom, const float *cto,
                        const int *m, const int *n, float *a, const int *lda, int *info);
FBR_EXPORT void dlascl_(const char *type, const int *kl, const int *ku, const double *cfrom, const double *cto,
                        const int *m, const int *n, double *a, const int *lda, int *info);
FBR_EXPORT void clascl_(const char *type, const int *kl, const int *ku, const float *cfrom, const float *cto,
                        const int *m, const int *n, float _Complex *a, const int *lda, int *info);
FBR_EXPORT void zlascl_(const char *type, const int *kl, const int *ku, const double *cfrom, const double *cto,
                        const int *m, const int *n, double _Complex *a, const int *lda, int *info);
FBR_EXPORT void slaqge_(int *m, int *n, float *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd,
                        float *amax, char *equed);
FBR_EXPORT void dlaqge_(int *m, int *n, double *a, int *lda, double *r, double *c, double *rowcnd, double *colcnd,
                        double *amax, char *equed);
FBR_EXPORT void slaqge2_(int *m, int *n, float *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd,
                         float *amax, char *equed);
FBR_EXPORT void dlaqge2_(int *m, int *n, double *a, int *lda, double *r, double *c, double *rowcnd, double *colcnd,
                         double *amax, char *equed);
FBR_EXPORT void claqge_(int *m, int *n, float _Complex *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd,
                        float *amax, char *equed);
FBR_EXPORT void zlaqge_(int *m, int *n, double _Complex *a, int *lda, double *r, double *c, double *rowcnd,
                        double *colcnd, double *amax, char *equed);
FBR_EXPORT void slaqgb_(int *m, int *n, int *kl, int *ku, float *ab, int *ldab, float *r, float *c, float *rowcnd,
                        float *colcnd, float *amax, char *equed);
FBR_EXPORT void dlaqgb_(int *m, int *n, int *kl, int *ku, double *ab, int *ldab, double *r, double *c, double *rowcnd,
                        double *colcnd, double *amax, char *equed);
FBR_EXPORT void claqgb_(int *m, int *n, int *kl, int *ku, float _Complex *ab, int *ldab, float *r, float *c,
                        float *rowcnd, float *colcnd, float *amax, char *equed);
FBR_EXPORT void zlaqgb_(int *m, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, double *r, double *c,
                        double *rowcnd, double *colcnd, double *amax, char *equed);
FBR_EXPORT void slaqsb_(char *uplo, int *n, int *kd, float *ab, int *ldab, float *s, float *scond, float *amax,
                        char *equed);
FBR_EXPORT void dlaqsb_(char *uplo, int *n, int *kd, double *ab, int *ldab, double *s, double *scond, double *amax,
                        char *equed);
FBR_EXPORT void claqsb_(char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, float *s, float *scond, float *amax,
                        char *equed);
FBR_EXPORT void zlaqsb_(char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, double *s, double *scond,
                        double *amax, char *equed);
FBR_EXPORT void slaqsp_(char *uplo, int *n, float *ap, float *s, float *scond, float *amax, char *equed);
FBR_EXPORT void dlaqsp_(char *uplo, int *n, double *ap, double *s, double *scond, double *amax, char *equed);
FBR_EXPORT void claqsp_(char *uplo, int *n, float _Complex *ap, float *s, float *scond, float *amax, char *equed);
FBR_EXPORT void zlaqsp_(char *uplo, int *n, double _Complex *ap, double *s, double *scond, double *amax, char *equed);
FBR_EXPORT void claqhp_(char *uplo, int *n, float _Complex *ap, float *s, float *scond, float *amax, char *equed);
FBR_EXPORT void zlaqhp_(char *uplo, int *n, double _Complex *ap, double *s, double *scond, double *amax, char *equed);
FBR_EXPORT void slaqsy_(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed);
FBR_EXPORT void dlaqsy_(char *uplo, int *n, double *a, int *lda, double *s, double *scond, double *amax, char *equed);
FBR_EXPORT void slaqsy2_(char *uplo, int *n, float *a, int *lda, float *s, float *scond, float *amax, char *equed);
FBR_EXPORT void dlaqsy2_(char *uplo, int *n, double *a, int *lda, double *s, double *scond, double *amax, char *equed);
FBR_EXPORT void claqsy_(char *uplo, int *n, float _Complex *a, int *lda, float *s, float *scond, float *amax,
                        char *equed);
FBR_EXPORT void zlaqsy_(char *uplo, int *n, double _Complex *a, int *lda, double *s, double *scond, double *amax,
                        char *equed);
FBR_EXPORT void claqhe_(char *uplo, int *n, float _Complex *a, int *lda, float *s, float *scond, float *amax,
                        char *equed);
FBR_EXPORT void zlaqhe_(char *uplo, int *n, double _Complex *a, int *lda, double *s, double *scond, double *amax,
                        char *equed);
/* TODO: Add remaining matrix scaling and equilibration declarations */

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
FBR_EXPORT void clacpy_(const char *uplo, const int *m, const int *n, const float _Complex *a, const int *lda,
                        float _Complex *b, const int *ldb);
FBR_EXPORT void zlacpy_(const char *uplo, const int *m, const int *n, const double _Complex *a, const int *lda,
                        double _Complex *b, const int *ldb);
FBR_EXPORT void slaset_(const char *uplo, const int *m, const int *n, const float *alpha, const float *beta, float *a,
                        const int *lda);
FBR_EXPORT void dlaset_(const char *uplo, const int *m, const int *n, const double *alpha, const double *beta,
                        double *a, const int *lda);
FBR_EXPORT void claset_(const char *uplo, const int *m, const int *n, const float _Complex *alpha,
                        const float _Complex *beta, float _Complex *a, const int *lda);
FBR_EXPORT void zlaset_(const char *uplo, const int *m, const int *n, const double _Complex *alpha,
                        const double _Complex *beta, double _Complex *a, const int *lda);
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
FBR_EXPORT void slassq2_(int *n, float *x, int *incx, float *scale, float *sumsq);
FBR_EXPORT void dlassq2_(int *n, double *x, int *incx, double *scale, double *sumsq);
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
FBR_EXPORT void sladiv_(float *a, float *b, float *c, float *d, float *p, float *q);
FBR_EXPORT void dladiv_(double *a, double *b, double *c, double *d, double *p, double *q);
FBR_EXPORT void cladiv_(float _Complex *a, float _Complex *b, float _Complex *c);
FBR_EXPORT void zladiv_(double *x_re, double *x_im, double *y_re, double *y_im, double *res_re, double *res_im);

/**
 * Eigenvalue Utilities - Divide-and-Conquer (52 operations)
 * LAED0-LAED9, LAEDA: D&C eigenvalue solver internals
 * LAEV2: Eigenvalues of 2×2 symmetric matrix
 * LAEXC, LAEIN, LAHQR, LAHRD: Eigenvalue helper routines
 * LAIC1, LALN2: Eigenvector update routines
 * LAQR0, LAQR1, LAQR2: QR algorithm variants
 */
/* TODO: Add 52 divide-and-conquer eigenvalue utility declarations */
FBR_EXPORT void slaqr0_(int *wantt, int *wantz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *wr, float *wi,
                        int *iloz, int *ihiz, float *z, int *ldz, float *work, int *lwork, int *info);
FBR_EXPORT void dlaqr0_(int *wantt, int *wantz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *wr, double *wi,
                        int *iloz, int *ihiz, double *z, int *ldz, double *work, int *lwork, int *info);
FBR_EXPORT void slaqr1_(int *n, float *h, int *ldh, float *sr1, float *si1, float *sr2, float *si2, float *v);
FBR_EXPORT void dlaqr1_(int *n, double *h, int *ldh, double *sr1, double *si1, double *sr2, double *si2, double *v);
FBR_EXPORT void slaqr2_(int *wantt, int *wantz, int *n, int *ktop, int *kbot, int *nw, float *h, int *ldh, int *iloz,
                        int *ihiz, float *z, int *ldz, int *ns, int *nd, float *sr, float *si, float *v, int *ldv,
                        int *nh, float *t, int *ldt, int *nv, float *wv, int *ldwv, float *work, int *lwork);
FBR_EXPORT void dlaqr2_(int *wantt, int *wantz, int *n, int *ktop, int *kbot, int *nw, double *h, int *ldh, int *iloz,
                        int *ihiz, double *z, int *ldz, int *ns, int *nd, double *sr, double *si, double *v, int *ldv,
                        int *nh, double *t, int *ldt, int *nv, double *wv, int *ldwv, double *work, int *lwork);
FBR_EXPORT void slaev2_(float *a, float *b, float *c, float *rt1, float *rt2, float *cs1, float *sn1);
FBR_EXPORT void dlaev2_(double *a, double *b, double *c, double *rt1, double *rt2, double *cs1, double *sn1);
FBR_EXPORT void slaic1_(int *job, int *j, float *x, float *sest, float *w, float *gamma, float *sestpr, float *s,
                        float *c__);
FBR_EXPORT void dlaic1_(int *job, int *j, double *x, double *sest, double *w, double *gamma, double *sestpr, double *s,
                        double *c__);
FBR_EXPORT void claic1_(int *job, int *j, float _Complex *x, float *sest, float _Complex *w, float _Complex *gamma,
                        float *sestpr, float _Complex *s, float _Complex *c__);
FBR_EXPORT void zlaic1_(int *job, int *j, double _Complex *x, double *sest, double _Complex *w, double _Complex *gamma,
                        double *sestpr, double _Complex *s, double _Complex *c__);
FBR_EXPORT void slaln2_(int *ltrans, int *na, int *nw, float *smin, float *ca, float *a, int *lda, float *d1, float *d2,
                        float *b, int *ldb, float *wr, float *wi, float *x, int *ldx, float *scale, float *xnorm,
                        int *info);
FBR_EXPORT void dlaln2_(int *ltrans, int *na, int *nw, double *smin, double *ca, double *a, int *lda, double *d1,
                        double *d2, double *b, int *ldb, double *wr, double *wi, double *x, int *ldx, double *scale,
                        double *xnorm, int *info);
FBR_EXPORT void slahqr_(char *job, char *compz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *wr, float *wi,
                        int *iloz, int *ihiz, float *z, int *ldz, int *info);
FBR_EXPORT void dlahqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *wr, double *wi,
                        int *iloz, int *ihiz, double *z, int *ldz, int *info);
FBR_EXPORT void slaein_(int *rightv, int *noinit, int *n, float *h, int *ldh, float *wr, float *wi, float *vr,
                        float *vi, float *b, int *ldb, float *work, float *eps3, float *smlnum, float *bignum,
                        int *info);
FBR_EXPORT void dlaein_(int *rightv, int *noinit, int *n, double *h, int *ldh, double *wr, double *wi, double *vr,
                        double *vi, double *b, int *ldb, double *work, double *eps3, double *smlnum, double *bignum,
                        int *info);
FBR_EXPORT void claein_(int *rightv, int *noinit, int *n, float _Complex *h, int *ldh, float _Complex *w,
                        float _Complex *v, float _Complex *b, int *ldb, float *rwork, float *eps3, float *smlnum,
                        int *info);
FBR_EXPORT void zlaein_(int *rightv, int *noinit, int *n, double _Complex *h, int *ldh, double _Complex *w,
                        double _Complex *v, double _Complex *b, int *ldb, double *rwork, double *eps3, double *smlnum,
                        int *info);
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
FBR_EXPORT void sgehd2_(int *n, int *ilo, int *ihi, float *A, int *lda, float *tau, float *work, int *info);
FBR_EXPORT void dgehd2_(int *n, int *ilo, int *ihi, double *A, int *lda, double *tau, double *work, int *info);
FBR_EXPORT void cgehd2_(int *n, int *ilo, int *ihi, float _Complex *A, int *lda, float _Complex *tau,
                        float _Complex *work, int *info);
FBR_EXPORT void zgehd2_(int *n, int *ilo, int *ihi, double _Complex *A, int *lda, double _Complex *tau,
                        double _Complex *work, int *info);
FBR_EXPORT void sgehrd_(const int *n, const int *ilo, const int *ihi, float *A, const int *lda, float *tau, float *work,
                        const int *lwork, int *info);
FBR_EXPORT void dgehrd_(int *n, int *ilo, int *ihi, double *a, int *lda, double *tau, double *work, int *lwork,
                        int *info);
FBR_EXPORT void cgehrd_(int *n, int *ilo, int *ihi, float _Complex *A, int *lda, float _Complex *tau,
                        float _Complex *work, int *lwork, int *info);
FBR_EXPORT void zgehrd_(int *n, int *ilo, int *ihi, double _Complex *A, int *lda, double _Complex *tau,
                        double _Complex *work, int *lwork, int *info);
FBR_EXPORT void slahrd_(int *n, int *k, int *nb, float *a, int *lda, float *tau, float *t, int *ldt, float *y, int *ldy,
                        int *info);
FBR_EXPORT void dlahrd_(int *n, int *k, int *nb, double *a, int *lda, double *tau, double *t, int *ldt, double *y,
                        int *ldy, int *info);
FBR_EXPORT void clahrd_(int *n, int *k, int *nb, float _Complex *a, int *lda, float _Complex *tau, float _Complex *t,
                        int *ldt, float _Complex *y, int *ldy);
FBR_EXPORT void zlahrd_(int *n, int *k, int *nb, double _Complex *a, int *lda, double _Complex *tau, double _Complex *t,
                        int *ldt, double _Complex *y, int *ldy);

/**
 * SVD and Bidiagonal Utilities (40 operations)
 * LASQ1-LASQ6: Positive definite bidiagonal SVD via dqds
 * LASD0-LASD8, LASDA, LASDQ, LASDT: SVD D&C internals
 * LASRT: Sort numbers
 */
FBR_EXPORT void slabrd_(int *m, int *n, int *nb, float *a, int *lda, float *d, float *e, float *tauq, float *taup,
                        float *x, int *ldx, float *y, int *ldy);
FBR_EXPORT void dlabrd_(int *m, int *n, int *nb, double *a, int *lda, double *d, double *e, double *tauq, double *taup,
                        double *x, int *ldx, double *y, int *ldy);
FBR_EXPORT void clabrd_(int *m, int *n, int *nb, float _Complex *a, int *lda, float *d, float *e, float _Complex *tauq,
                        float _Complex *taup, float _Complex *x, int *ldx, float _Complex *y, int *ldy);
FBR_EXPORT void zlabrd_(int *m, int *n, int *nb, double _Complex *a, int *lda, double *d, double *e,
                        double _Complex *tauq, double _Complex *taup, double _Complex *x, int *ldx, double _Complex *y,
                        int *ldy);
FBR_EXPORT void sgebd2_(int *m, int *n, float *A, int *lda, float *d, float *e, float *tauq, float *taup, float *work,
                        int *info);
FBR_EXPORT void dgebd2_(int *m, int *n, double *a, int *lda, double *d, double *e, double *tauq, double *taup,
                        double *work, int *info);
FBR_EXPORT void cgebd2_(int *m, int *n, float _Complex *a, int *lda, float *d, float *e, float _Complex *tauq,
                        float _Complex *taup, float _Complex *work, int *info);
FBR_EXPORT void zgebd2_(int *m, int *n, double _Complex *a, int *lda, double *d, double *e, double _Complex *tauq,
                        double _Complex *taup, double _Complex *work, int *info);
FBR_EXPORT void sgebrd_(const int *m, const int *n, float *A, const int *lda, float *d, float *e, float *tauq,
                        float *taup, float *work, const int *lwork, int *info);
FBR_EXPORT void dgebrd_(const int *m, const int *n, double *a, const int *lda, double *d, double *e, double *tauq,
                        double *taup, double *work, const int *lwork, int *info);
FBR_EXPORT void cgebrd_(int *m, int *n, float _Complex *a, int *lda, float *d, float *e, float _Complex *tauq,
                        float _Complex *taup, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void zgebrd_(int *m, int *n, double _Complex *a, int *lda, double *d, double *e, double _Complex *tauq,
                        double _Complex *taup, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void sorgbd_(const int *m, const int *n, float *A, const int *lda, float *work, const int *lwork, int *info);
FBR_EXPORT void dorgbd_(const int *m, const int *n, double *a, const int *lda, double *work, const int *lwork,
                        int *info);
FBR_EXPORT void sbdsdc_(char *uplo, char *compq, int *n, float *d, float *e, float *u, int *ldu, float *vt, int *ldvt,
                        float *q, int *iq, float *work, int *iwork, int *info);
FBR_EXPORT void dbdsdc_(char *uplo, char *compq, int *n, double *d, double *e, double *u, int *ldu, double *vt,
                        int *ldvt, double *q, int *iq, double *work, int *iwork, int *info);
FBR_EXPORT void sbdsqr_(const char *uplo, const int *n, const int *ncvt, const int *nru, const int *ncc, float *d,
                        float *e, float *VT, const int *ldvt, float *U, const int *ldu, float *C, const int *ldc,
                        float *work, int *info);
FBR_EXPORT void dbdsqr_(const char *uplo, const int *n, const int *ncvt, const int *nru, const int *ncc, double *d,
                        double *e, double *vt, const int *ldvt, double *u, const int *ldu, double *c, const int *ldc,
                        double *work, int *info);
FBR_EXPORT void cbdsqr_(char *uplo, int *n, int *ncvt, int *nru, int *ncc, float *d, float *e, float _Complex *VT,
                        int *ldvt, float _Complex *U, int *ldu, float _Complex *C, int *ldc, float *rwork, int *info);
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
FBR_EXPORT void slasdx_(int *icompq, int *nl, int *nr, int *sqre, float *d, float *z, float *deltak, float *delta,
                        float *rho, int *nk, float *z2, float *work, int *info);
FBR_EXPORT void dlasdx_(int *icompq, int *nl, int *nr, int *sqre, double *d, double *z, double *deltak, double *delta,
                        double *rho, int *nk, double *z2, double *work, int *info);
FBR_EXPORT void slasdq_(const char *uplo, int *sqre, int *n, int *ncvt, int *nru, int *ncc, float *d, float *e,
                        float *vt, int *ldvt, float *u, int *ldu, float *c, int *ldc, float *work, int *info);
FBR_EXPORT void dlasdq_(const char *uplo, int *sqre, int *n, int *ncvt, int *nru, int *ncc, double *d, double *e,
                        double *vt, int *ldvt, double *u, int *ldu, double *c, int *ldc, double *work, int *info);
FBR_EXPORT void slasdt_(int *n, int *lvl, int *lnode, int *inode, int *ndiml, int *ndimr, int *msub);
FBR_EXPORT void dlasdt_(int *n, int *lvl, int *lnode, int *inode, int *ndiml, int *ndimr, int *msub);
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
                        const float *e, const float *pivmin, int *eigcnt, int *lcnt, int *rcnt, int *info);
FBR_EXPORT void dlarrc_(const char *jobt, const int *n, const double *vl, const double *vu, const double *d,
                        const double *e, const double *pivmin, int *eigcnt, int *lcnt, int *rcnt, int *info);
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
                        float *werr, float *work, int *iwork, float *pivmin, float *spdiam, int *info);
FBR_EXPORT void dlarrj_(int *n, double *d, double *e2, int *ifirst, int *ilast, double *rtol, int *offset, double *w,
                        double *werr, double *work, int *iwork, double *pivmin, double *spdiam, int *info);
FBR_EXPORT void slarrk_(int *n, int *iw, float *gl, float *gu, float *d, float *e2, float *pivmin, float *reltol,
                        float *w, float *werr, int *info);
FBR_EXPORT void dlarrk_(int *n, int *iw, double *gl, double *gu, double *d, double *e2, double *pivmin, double *reltol,
                        double *w, double *werr, int *info);
FBR_EXPORT void slarrf_(int *n, float *d, float *l, float *ld, int *clstrt, int *clend, float *w, float *wgap,
                        float *werr, float *spdiam, float *clgapl, float *clgapr, float *pivmin, float *sigma,
                        float *dplus, float *lplus, float *work, int *info);
FBR_EXPORT void dlarrf_(int *n, double *d, double *l, double *ld, int *clstrt, int *clend, double *w, double *wgap,
                        double *werr, double *spdiam, double *clgapl, double *clgapr, double *pivmin, double *sigma,
                        double *dplus, double *lplus, double *work, int *info);
FBR_EXPORT void slarrr_(int *n, float *d, float *e, int *info);
FBR_EXPORT void dlarrr_(int *n, double *d, double *e, int *info);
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
FBR_EXPORT void slaqp2_(int *m, int *n, int *offset, float *a, int *lda, int *jpvt, float *tau, float *vn1, float *vn2,
                        float *work);
FBR_EXPORT void dlaqp2_(int *m, int *n, int *offset, double *a, int *lda, int *jpvt, double *tau, double *vn1,
                        double *vn2, double *work);
FBR_EXPORT void claqp2_(int *m, int *n, int *offset, float _Complex *a, int *lda, int *jpvt, float _Complex *tau,
                        float *vn1, float *vn2, float _Complex *work);
FBR_EXPORT void zlaqp2_(int *m, int *n, int *offset, double _Complex *a, int *lda, int *jpvt, double _Complex *tau,
                        double *vn1, double *vn2, double _Complex *work);
FBR_EXPORT void slaqps_(int *m, int *n, int *offset, int *nb, int *kb, float *a, int *lda, int *jpvt, float *tau,
                        float *vn1, float *vn2, float *auxv, float *f, int *ldf);
FBR_EXPORT void dlaqps_(int *m, int *n, int *offset, int *nb, int *kb, double *a, int *lda, int *jpvt, double *tau,
                        double *vn1, double *vn2, double *auxv, double *f, int *ldf);
FBR_EXPORT void claqps_(int *m, int *n, int *offset, int *nb, int *kb, float _Complex *a, int *lda, int *jpvt,
                        float _Complex *tau, float *vn1, float *vn2, float _Complex *auxv, float _Complex *f, int *ldf);
FBR_EXPORT void zlaqps_(int *m, int *n, int *offset, int *nb, int *kb, double _Complex *a, int *lda, int *jpvt,
                        double _Complex *tau, double *vn1, double *vn2, double _Complex *auxv, double _Complex *f,
                        int *ldf);
FBR_EXPORT void slarnv_(int *idist, int *iseed, int *n, float *x);
FBR_EXPORT void dlarnv_(int *idist, int *iseed, int *n, double *x);
FBR_EXPORT void slarge_(int *n, float *a, int *lda, int *iseed, float *work, int *info);
FBR_EXPORT void dlarge_(int *n, double *a, int *lda, int *iseed, double *work, int *info);
FBR_EXPORT void clarnv_(int *idist, int *iseed, int *n, float _Complex *x);
FBR_EXPORT void zlarnv_(int *idist, int *iseed, int *n, double _Complex *x);
FBR_EXPORT void clarnt_(const char *uplo, const char *diag, const int *n, float _Complex *a, const int *lda, int *iseed,
                        const float _Complex *work, int *info);
FBR_EXPORT void zlarnt_(const char *uplo, const char *diag, const int *n, double _Complex *a, const int *lda,
                        int *iseed, const double *work, int *info);
FBR_EXPORT void cnstb_(const int *n, const int *kl, const int *ku, float _Complex *ab, const int *ldab, int *iseed,
                       const float _Complex *work, int *info);
FBR_EXPORT void znstb_(const int *n, const int *kl, const int *ku, double _Complex *ab, const int *ldab, int *iseed,
                       const double _Complex *work, int *info);
FBR_EXPORT void slarz_(char *side, int *m, int *n, int *l, float *v, int *incv, float *tau, float *c, int *ldc,
                       float *work);
FBR_EXPORT void dlarz_(char *side, int *m, int *n, int *l, double *v, int *incv, double *tau, double *c, int *ldc,
                       double *work);
FBR_EXPORT void clarz_(char *side, int *m, int *n, int *l, float _Complex *v, int *incv, float _Complex *tau,
                       float _Complex *c, int *ldc, float _Complex *work);
FBR_EXPORT void zlarz_(char *side, int *m, int *n, int *l, double _Complex *v, int *incv, double _Complex *tau,
                       double _Complex *c, int *ldc, double _Complex *work);
FBR_EXPORT void slarzb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, int *l, float *v,
                        int *ldv, float *t, int *ldt, float *c, int *ldc, float *work, int *ldwork);
FBR_EXPORT void dlarzb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, int *l, double *v,
                        int *ldv, double *t, int *ldt, double *c, int *ldc, double *work, int *ldwork);
FBR_EXPORT void clarzb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, int *l,
                        float _Complex *v, int *ldv, float _Complex *t, int *ldt, float _Complex *c, int *ldc,
                        float _Complex *work, int *ldwork);
FBR_EXPORT void zlarzb_(char *side, char *trans, char *direct, char *storev, int *m, int *n, int *k, int *l,
                        double _Complex *v, int *ldv, double _Complex *t, int *ldt, double _Complex *c, int *ldc,
                        double _Complex *work, int *ldwork);
FBR_EXPORT void slarzt_(char *direct, char *storev, int *n, int *k, float *v, int *ldv, float *tau, float *t, int *ldt);
FBR_EXPORT void dlarzt_(char *direct, char *storev, int *n, int *k, double *v, int *ldv, double *tau, double *t,
                        int *ldt);
FBR_EXPORT void clarzt_(char *direct, char *storev, int *n, int *k, float _Complex *v, int *ldv, float _Complex *tau,
                        float _Complex *t, int *ldt);
FBR_EXPORT void zlarzt_(char *direct, char *storev, int *n, int *k, double _Complex *v, int *ldv, double _Complex *tau,
                        double _Complex *t, int *ldt);
FBR_EXPORT void slatrz_(int *m, int *n, int *l, float *a, int *lda, float *tau, float *work);
FBR_EXPORT void dlatrz_(int *m, int *n, int *l, double *a, int *lda, double *tau, double *work);
FBR_EXPORT void clatrz_(int *m, int *n, int *l, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work);
FBR_EXPORT void zlatrz_(int *m, int *n, int *l, double _Complex *a, int *lda, double _Complex *tau,
                        double _Complex *work);
FBR_EXPORT void slatrd_(char *uplo, int *n, int *nb, float *a, int *lda, float *e, float *tau, float *w, int *ldw);
FBR_EXPORT void dlatrd_(char *uplo, int *n, int *nb, double *a, int *lda, double *e, double *tau, double *w, int *ldw);
FBR_EXPORT void clatrd_(char *uplo, int *n, int *nb, float _Complex *a, int *lda, float *e, float _Complex *tau,
                        float _Complex *w, int *ldw);
FBR_EXPORT void zlatrd_(char *uplo, int *n, int *nb, double _Complex *a, int *lda, double *e, double _Complex *tau,
                        double _Complex *w, int *ldw);
FBR_EXPORT void slatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, float *a, int *lda, float *x,
                        float *scale, float *cnorm, int *info);
FBR_EXPORT void dlatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, double *a, int *lda, double *x,
                        double *scale, double *cnorm, int *info);
FBR_EXPORT void clatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, float _Complex *a, int *lda,
                        float _Complex *x, float *scale, float *cnorm, int *info);
FBR_EXPORT void zlatrs_(char *uplo, char *trans, char *diag, char *normin, int *n, double _Complex *a, int *lda,
                        double _Complex *x, double *scale, double *cnorm, int *info);
FBR_EXPORT void slatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, float *ab, int *ldab,
                        float *x, float *scale, float *cnorm, int *info);
FBR_EXPORT void dlatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, double *ab, int *ldab,
                        double *x, double *scale, double *cnorm, int *info);
FBR_EXPORT void clatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, float _Complex *ab,
                        int *ldab, float _Complex *x, float *scale, float *cnorm, int *info);
FBR_EXPORT void zlatbs_(char *uplo, char *trans, char *diag, char *normin, int *n, int *kd, double _Complex *ab,
                        int *ldab, double _Complex *x, double *scale, double *cnorm, int *info);
FBR_EXPORT void slatps_(char *uplo, char *trans, char *diag, char *normin, int *n, float *ap, float *x, float *scale,
                        float *cnorm, int *info);
FBR_EXPORT void dlatps_(char *uplo, char *trans, char *diag, char *normin, int *n, double *ap, double *x, double *scale,
                        double *cnorm, int *info);
FBR_EXPORT void clatps_(char *uplo, char *trans, char *diag, char *normin, int *n, float _Complex *ap,
                        float _Complex *x, float *scale, float *cnorm, int *info);
FBR_EXPORT void zlatps_(char *uplo, char *trans, char *diag, char *normin, int *n, double _Complex *ap,
                        double _Complex *x, double *scale, double *cnorm, int *info);
FBR_EXPORT void slatdf_(int *ijob, int *n, float *z, int *ldz, float *rhs, float *rdsum, float *rdscal, int *ipiv,
                        int *jpiv);
FBR_EXPORT void dlatdf_(int *ijob, int *n, double *z, int *ldz, double *rhs, double *rdsum, double *rdscal, int *ipiv,
                        int *jpiv);
FBR_EXPORT void clatdf_(int *ijob, int *n, float _Complex *z, int *ldz, float _Complex *rhs, float *rdsum,
                        float *rdscal, int *ipiv, int *jpiv);
FBR_EXPORT void zlatdf_(int *ijob, int *n, double _Complex *z, int *ldz, double _Complex *rhs, double *rdsum,
                        double *rdscal, int *ipiv, int *jpiv);
FBR_EXPORT void strsm_ex_(char *side, char *uplo, char *transa, char *diag, int *m, int *n, float *alpha, float *a,
                          int *lda, float *b, int *ldb, int *info);
FBR_EXPORT void dtrsm_ex_(char *side, char *uplo, char *transa, char *diag, int *m, int *n, double *alpha, double *a,
                          int *lda, double *b, int *ldb, int *info);
FBR_EXPORT void ctrsm_ex_(char *side, char *uplo, char *transa, char *diag, int *m, int *n, float _Complex *alpha,
                          float _Complex *a, int *lda, float _Complex *b, int *ldb, int *info);
FBR_EXPORT void ztrsm_ex_(char *side, char *uplo, char *transa, char *diag, int *m, int *n, double _Complex *alpha,
                          double _Complex *a, int *lda, double _Complex *b, int *ldb, int *info);

/**
 * Triangular and RZ Factorization Utilities (20 operations)
 * LARZ, LARZB, LARZT, LATRZ: RZ factorization operations
 * LATRD: Reduce symmetric to tridiagonal
 */
/* TODO: Add 20 triangular and RZ utility declarations */
/* TODO: Add remaining 8 packed and 2x2 triangular solver declarations */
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
FBR_EXPORT void clargv_(const int *n, float _Complex *x, const int *incx, float _Complex *y, const int *incy,
                        float *c, const int *incc);
FBR_EXPORT void zlargv_(const int *n, double _Complex *x, const int *incx, double _Complex *y, const int *incy,
                        double *c, const int *incc);
/* TODO: Add remaining matrix multiplication and UU^T declarations */

/**
 * Complex-Only Utilities (12 operations)
 * LACRM: Multiply real by complex
 * LACRT: Apply plane rotation (complex)
 * LAESY: Solve 2×2 system (complex)
 * CSPMV, CSPR: Complex symmetric packed operations
 * CSYMV: Complex symmetric matrix-vector
 */
FBR_EXPORT void clacrm_(int *m, int *n, float _Complex *a, int *lda, float *b, int *ldb, float _Complex *c, int *ldc);
FBR_EXPORT void zlacrm_(int *m, int *n, double _Complex *a, int *lda, double *b, int *ldb, double _Complex *c,
                        int *ldc);
FBR_EXPORT void claesy_(float _Complex *a, float _Complex *b, float _Complex *c, float _Complex *rt1,
                        float _Complex *rt2, float _Complex *evscal, float _Complex *cs1, float _Complex *sn1);
FBR_EXPORT void zlaesy_(double _Complex *a, double _Complex *b, double _Complex *c, double _Complex *rt1,
                        double _Complex *rt2, double _Complex *evscal, double _Complex *cs1, double _Complex *sn1);
FBR_EXPORT void clacrt_(int *n, float _Complex *cx, int *incx, float _Complex *cy, int *incy, float _Complex *c,
                        float _Complex *s);
FBR_EXPORT void zlacrt_(int *n, double _Complex *cx, int *incx, double _Complex *cy, int *incy, double _Complex *c,
                        double _Complex *s);
/* TODO: Add remaining complex-only utility declarations */

/**
 * Generalized Eigenvalue Utilities (16 operations)
 * TGEX2: Swap diagonal blocks (2×2)
 * TGSY2: Solve generalized Sylvester equation (2×2)
 * SLAGS2, SLAGV2: 2×2 SVD and eigenvalue problems
 */
FBR_EXPORT void slaexc_(int *wantq, int *n, float *t, int *ldt, float *q, int *ldq, int *j1, int *n1, int *n2,
                        float *work, int *info);
FBR_EXPORT void dlaexc_(int *wantq, int *n, double *t, int *ldt, double *q, int *ldq, int *j1, int *n1, int *n2,
                        double *work, int *info);
FBR_EXPORT void claexc_(int *wantq, int *n, float _Complex *t, int *ldt, float _Complex *q, int *ldq, int *j1, int *n1,
                        int *n2, float _Complex *work, int *info);
FBR_EXPORT void zlaexc_(int *wantq, int *n, double _Complex *t, int *ldt, double _Complex *q, int *ldq, int *j1,
                        int *n1, int *n2, double _Complex *work, int *info);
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
FBR_EXPORT void slagv2_(float *a, int *lda, float *b, int *ldb, float *alphar, float *alphai, float *beta, float *csl,
                        float *snl, float *csr, float *snr);
FBR_EXPORT void dlagv2_(double *a, int *lda, double *b, int *ldb, double *alphar, double *alphai, double *beta,
                        double *csl, double *snl, double *csr, double *snr);
FBR_EXPORT void slagn2_(float *a, int *lda, float *b, int *ldb, float *alphar, float *alphai, float *beta, float *q,
                        float *z, int *info);
FBR_EXPORT void dlagn2_(double *a, int *lda, double *b, int *ldb, double *alphar, double *alphai, double *beta,
                        int *info);
FBR_EXPORT void clagv2_(float _Complex *a, int *lda, float _Complex *b, int *ldb, float _Complex *alpha,
                        float _Complex *beta, float *csl, float _Complex *snl, float *csr, float _Complex *snr);
FBR_EXPORT void zlagv2_(double _Complex *a, int *lda, double _Complex *b, int *ldb, double _Complex *alpha,
                        double _Complex *beta, double *csl, double _Complex *snl, double *csr, double _Complex *snr);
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
FBR_EXPORT void srscl_(int *n, float *sa, float *sx, int *incx);
FBR_EXPORT void drscl_(int *n, double *sa, double *sx, int *incx);
FBR_EXPORT void csrscl_(int *n, float *sa, float _Complex *sx, int *incx);
FBR_EXPORT void zdrscl_(int *n, double *sa, double _Complex *sx, int *incx);
FBR_EXPORT int ilaenv_(const int *ispec, const char *name, const char *opts, const int *n1, const int *n2,
                       const int *n3, const int *n4);
FBR_EXPORT int iladlc_(int *m, int *n, double *a, int *lda);
FBR_EXPORT int iladlr_(int *m, int *n, double *a, int *lda);
FBR_EXPORT int icmax1_(int *n, float _Complex *cx, int *incx);
FBR_EXPORT float scsum1_(int *n, float _Complex *cx, int *incx);
FBR_EXPORT double dzsum1_(int *n, double _Complex *cx, int *incx);
/* LSAME and XERBLA are declared in blas_reference.h. */

#ifdef __cplusplus
}
#endif

#endif /* LAPACK_AUXILIARY_REFERENCE_H */

