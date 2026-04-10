#ifndef LAPACK_FORWARD_DECLS_H
#define LAPACK_FORWARD_DECLS_H

/* Forward declarations for LAPACK computational routines called by drivers
   
   NOTE: Do NOT include <complex.h> - C99/C23 native _Complex and _Imaginary
   are compiler built-ins in Clang and don't require <complex.h>.
   The Windows SDK <complex.h> would define struct types incompatible with
   our C23 native complex math library.
*/

/* QR factorization */
void dgeqrf_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
void sgeqrf_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
void cgeqrf_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work, int *lwork,
             int *info);
void zgeqrf_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work, int *lwork,
             int *info);

/* Singular value decomposition */
void dgesvd_(char *jobu, char *jobvt, int *m, int *n, double *a, int *lda, double *s, double *u, int *ldu, double *vt,
             int *ldvt, double *work, int *lwork, int *info);
void sgesvd_(char *jobu, char *jobvt, int *m, int *n, float *a, int *lda, float *s, float *u, int *ldu, float *vt,
             int *ldvt, float *work, int *lwork, int *info);
void cgesvd_(char *jobu, char *jobvt, int *m, int *n, float _Complex *a, int *lda, float *s, float _Complex *u,
             int *ldu, float _Complex *vt, int *ldvt, float _Complex *work, int *lwork, int *info);
void zgesvd_(char *jobu, char *jobvt, int *m, int *n, double _Complex *a, int *lda, double *s, double _Complex *u,
             int *ldu, double _Complex *vt, int *ldvt, double _Complex *work, int *lwork, double *rwork, int *info);

/* QR operations */
void dormqr_(char *side, char *trans, int *m, int *n, int *k, double *a, int *lda, double *tau, double *c, int *ldc,
             double *work, int *lwork, int *info);
void sormqr_(char *side, char *trans, int *m, int *n, int *k, float *a, int *lda, float *tau, float *c, int *ldc,
             float *work, int *lwork, int *info);

/* Triangular solve */
void dtrtrs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb,
             int *info);
void strtrs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, int *info);

/* LQ factorization */
void dgelqf_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
void sgelqf_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *lwork, int *info);

/* QL factorization */
void dgeqlf_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
void sgeqlf_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *lwork, int *info);

/* RQ factorization */
void dgerqf_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
void sgerqf_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *lwork, int *info);

/* Eigenvalue decomposition */
void dsyev_(char *jobz, char *uplo, int *n, double *a, int *lda, double *w, double *work, int *lwork, int *info);
void ssyev_(char *jobz, char *uplo, int *n, float *a, int *lda, float *w, float *work, int *lwork, int *info);

/* Generalized eigenvalue problem */
void dggev_(char *jobvl, char *jobvr, int *n, double *a, int *lda, double *b, int *ldb, double *alphar, double *alphai,
            double *beta, double *vl, int *ldvl, double *vr, int *ldvr, double *work, int *lwork, int *info);
void sggev_(char *jobvl, char *jobvr, int *n, float *a, int *lda, float *b, int *ldb, float *alphar, float *alphai,
            float *beta, float *vl, int *ldvl, float *vr, int *ldvr, float *work, int *lwork, int *info);

/* Eigenvalue solver with select function */
void dgees_(char *jobvs, char *sort, int (*select)(const double *, const double *), int *n, double *a,
            int *lda, int *sdim, double *wr, double *wi, double *vs, int *ldvs, double *work, int *lwork, int *bwork,
            int *info);
void sgees_(char *jobvs, char *sort, int (*select)(const float *, const float *), int *n, float *a,
            int *lda, int *sdim, float *wr, float *wi, float *vs, int *ldvs, float *work, int *lwork, int *bwork,
            int *info);

/* Linear least squares solve */
void dgels_(char *trans, int *m, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, double *work, int *lwork,
            int *info);
void sgels_(char *trans, int *m, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, float *work, int *lwork,
            int *info);

/* BLAS Level 1 Operations - used by LAPACK */
void dlarfg_(const int *n, double *alpha, double *x, const int *incx, double *tau);
void slarfg_(const int *n, float *alpha, float *x, const int *incx, float *tau);
void clarfg_(const int *n, float _Complex *alpha, float _Complex *x, const int *incx, float _Complex *tau);
void zlarfg_(const int *n, double _Complex *alpha, double _Complex *x, const int *incx, double _Complex *tau);

/* BLAS Level 2 Operations - used by LAPACK */
void dgemv_(char *trans, int *m, int *n, double *alpha, double *a, int *lda, double *x, int *incx, double *beta,
            double *y, int *incy);
void sgemv_(char *trans, int *m, int *n, float *alpha, float *a, int *lda, float *x, int *incx, float *beta, float *y,
            int *incy);
void dger_(int *m, int *n, double *alpha, double *x, int *incx, double *y, int *incy, double *a, int *lda);
void sger_(int *m, int *n, float *alpha, float *x, int *incx, float *y, int *incy, float *a, int *lda);

/* Additional LAPACK computational routines */
void dgetrf_(int *m, int *n, double *a, int *lda, int *ipiv, int *info);
void sgetrf_(int *m, int *n, float *a, int *lda, int *ipiv, int *info);
void dpotrf_(char *uplo, int *n, double *a, int *lda, int *info);
void spotrf_(char *uplo, int *n, float *a, int *lda, int *info);
void dsteqr_(char *compz, int *n, double *d, double *e, double *z, int *ldz, double *work, int *info);
void ssteqr_(char *compz, int *n, float *d, float *e, float *z, int *ldz, float *work, int *info);
FBR_EXPORT void sstedc_(const char *compz, const int *n, float *d, float *e, float *z, const int *ldz, float *work,
                        const int *lwork, int *iwork, const int *liwork, int *info);
FBR_EXPORT void dstedc_(const char *compz, const int *n, double *d, double *e, double *z, const int *ldz, double *work,
                        const int *lwork, int *iwork, const int *liwork, int *info);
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
FBR_EXPORT void ssyevr_(const char *jobz, const char *range, const char *uplo, const int *n, float *a, const int *lda,
                        const float *vl, const float *vu, const int *il, const int *iu, const float *abstol, int *m,
                        float *w, float *z, const int *ldz, int *isuppz, float *work, const int *lwork, int *iwork,
                        const int *liwork, int *info);
FBR_EXPORT void dsyevr_(const char *jobz, const char *range, const char *uplo, const int *n, double *a, const int *lda,
                        const double *vl, const double *vu, const int *il, const int *iu, const double *abstol, int *m,
                        double *w, double *z, const int *ldz, int *isuppz, double *work, const int *lwork, int *iwork,
                        const int *liwork, int *info);
FBR_EXPORT void cstedc_(char *compz, int *n, float *d, float *e, float _Complex *z, int *ldz, float _Complex *work,
                        int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void zstedc_(char *compz, int *n, double *d, double *e, double _Complex *z, int *ldz, double _Complex *work,
                        int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void sstegr_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu,
                        float *abstol, int *m, float *w, float *z, int *ldz, int *isuppz, float *work, int *lwork,
                        int *iwork, int *liwork, int *info);
FBR_EXPORT void dstegr_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu, int *il, int *iu,
                        double *abstol, int *m, double *w, double *z, int *ldz, int *isuppz, double *work, int *lwork,
                        int *iwork, int *liwork, int *info);
FBR_EXPORT void csteqr_(char *compz, int *n, float *d, float *e, float _Complex *z, int *ldz, float *work, int *info);
FBR_EXPORT void zsteqr_(char *compz, int *n, double *d, double *e, double _Complex *z, int *ldz, double *work,
                        int *info);
FBR_EXPORT void cstegr_(char *jobz, char *range, int *n, float *d, float *e, float *vl, float *vu, int *il, int *iu,
                        float *abstol, int *m, float *w, float _Complex *z, int *ldz, int *isuppz, float *work,
                        int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void zstegr_(char *jobz, char *range, int *n, double *d, double *e, double *vl, double *vu, int *il, int *iu,
                        double *abstol, int *m, double *w, double _Complex *z, int *ldz, int *isuppz, double *work,
                        int *lwork, int *iwork, int *liwork, int *info);

/* Complex auxiliary function declarations */
void zlacgv_(int *n, double _Complex *x, int *incx);
void clacgv_(int *n, float _Complex *x, int *incx);


/* === Auto-generated no-underscore LAPACK C aliases === */
void cgerq2_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work, int *info);
void cgerqf_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work, int *lwork,
             int *info);
void cgtrfs_(char *trans, int *n, int *nrhs, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *dlf, float _Complex *df, float _Complex *duf, float _Complex *du2, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info); void cgtrfs(char *trans, int *n, int *nrhs, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *dlf, float _Complex *df, float _Complex *duf, float _Complex *du2, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void cpbrfs_(char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info); void cpbrfs(char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void cptrfs_(char *uplo, int *n, int *nrhs, float *d, float _Complex *e, float *df, float _Complex *ef, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info); void cptrfs(char *uplo, int *n, int *nrhs, float *d, float _Complex *e, float *df, float _Complex *ef, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void cungr2_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau, float _Complex *work,
             int *info);
void cungrq_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau, float _Complex *work,
             int *lwork, int *info);
void cunmrq_(char *side, char *trans, int *m, int *n, int *k, float _Complex *a, int *lda, float _Complex *tau,
             float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
void dgerq2_(int *m, int *n, double *A, int *lda, double *tau, double *work, int *info);
void dorgr2_(int *m, int *n, int *k, double *a, int *lda, const double *tau, double *work, int *info);
void dpbrfs_(char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *afb, int *ldafb, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info); void dpbrfs(char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *afb, int *ldafb, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);
FBR_EXPORT void dsyevd_(const char *jobz, const char *uplo, const int *n, double *a, const int *lda, double *w,
                        double *work, const int *lwork, int *iwork, const int *liwork, int *info);
FBR_EXPORT void dsyevx_(const char *jobz, const char *range, const char *uplo, const int *n, double *a, const int *lda,
                        const double *vl, const double *vu, const int *il, const int *iu, const double *abstol, int *m,
                        double *w, double *z, const int *ldz, double *work, const int *lwork, int *iwork, int *ifail,
                        int *info);
void sgerq2_(int *m, int *n, float *A, int *lda, float *tau, float *work, int *info);
void sorgr2_(int *m, int *n, int *k, float *a, int *lda, const float *tau, float *work, int *info);
void spbrfs_(char *uplo, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info); void spbrfs(char *uplo, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
FBR_EXPORT void ssyevd_(const char *jobz, const char *uplo, const int *n, float *a, const int *lda, float *w,
                        float *work, const int *lwork, int *iwork, const int *liwork, int *info);
FBR_EXPORT void ssyevx_(const char *jobz, const char *range, const char *uplo, const int *n, float *a, const int *lda,
                        const float *vl, const float *vu, const int *il, const int *iu, const float *abstol, int *m,
                        float *w, float *z, const int *ldz, float *work, const int *lwork, int *iwork, int *ifail,
                        int *info);
void zgerq2_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work, int *info);
void zgerqf_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work, int *lwork,
             int *info);
void zgtrfs_(char *trans, int *n, int *nrhs, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *dlf, double _Complex *df, double _Complex *duf, double _Complex *du2, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info); void zgtrfs(char *trans, int *n, int *nrhs, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *dlf, double _Complex *df, double _Complex *duf, double _Complex *du2, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zlacrt_(int *n, double _Complex *cx, int *incx, double _Complex *cy, int *incy, double _Complex *c,
             double _Complex *s);
void zpbrfs_(char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *afb, int *ldafb, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info); void zpbrfs(char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *afb, int *ldafb, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zptrfs_(char *uplo, int *n, int *nrhs, double *d, double _Complex *e, double *df, double _Complex *ef, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info); void zptrfs(char *uplo, int *n, int *nrhs, double *d, double _Complex *e, double *df, double _Complex *ef, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zungr2_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau, double _Complex *work,
             int *info);
void zungrq_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau, double _Complex *work,
             int *lwork, int *info);
void zunmrq_(char *side, char *trans, int *m, int *n, int *k, double _Complex *a, int *lda, double _Complex *tau,
             double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info);
/* === End auto-generated === */
/* Auto-generated no-underscore LAPACK C aliases */
/* end Auto-generated no-underscore LAPACK C aliases */

/* Non-void return type LAPACK aliases (norm, machine param functions) */
double dlamch(const char *cmach);
double dlapy2(double *x, double *y);
double dlapy3(double *x, double *y, double *z);
int dlasq6(int *i0, int *n0, double *z, int *pp);
float slamch(const char *cmach);
float slapy2(float *x, float *y);
float slapy3(float *x, float *y, float *z);
int slasq6(int *i0, int *n0, float *z, int *pp);
double znrm2(const int *n_ptr, const double _Complex *x, const int *incx_ptr);
/* end non-void LAPACK aliases */

/* Forward declarations for recently-added implementations */
void ctrtrs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const float _Complex *a, int *lda, float _Complex *b, int *ldb, int *info);
void ztrtrs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const double _Complex *a, int *lda, double _Complex *b, int *ldb, int *info);
void stbtrs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *b, int *ldb, int *info);
void dtbtrs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *b, int *ldb, int *info);
void ctbtrs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *b, int *ldb, int *info);
void ztbtrs_(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *b, int *ldb, int *info);
void stptrs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, float *ap, float *b, int *ldb, int *info);
void dtptrs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, double *ap, double *b, int *ldb, int *info);
void ctptrs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, float _Complex *ap, float _Complex *b, int *ldb, int *info);
void ztptrs_(char *uplo, char *trans, char *diag, int *n, int *nrhs, double _Complex *ap, double _Complex *b, int *ldb, int *info);
void strcon_(char *norm, char *uplo, char *diag, int *n, float *a, int *lda, float *rcond, float *work, int *iwork, int *info);
void dtrcon_(char *norm, char *uplo, char *diag, int *n, double *a, int *lda, double *rcond, double *work, int *iwork, int *info);
void ctrcon_(char *norm, char *uplo, char *diag, int *n, float _Complex *a, int *lda, float *rcond, float _Complex *work, int *info);
void ztrcon_(char *norm, char *uplo, char *diag, int *n, double _Complex *a, int *lda, double *rcond, double _Complex *work, int *info);
void stbcon_(char *norm, char *uplo, char *diag, int *n, int *kd, float *ab, int *ldab, float *rcond, float *work, int *iwork, int *info);
void dtbcon_(char *norm, char *uplo, char *diag, int *n, int *kd, double *ab, int *ldab, double *rcond, double *work, int *iwork, int *info);
void stpcon_(char *norm, char *uplo, char *diag, int *n, float *ap, float *rcond, float *work, int *iwork, int *info);
void dtpcon_(char *norm, char *uplo, char *diag, int *n, double *ap, double *rcond, double *work, int *iwork, int *info);
void sgecon_(char *norm, int *n, float *a, int *lda, float *anorm, float *rcond, float *work, int *iwork, int *info);
void dgecon_(char *norm, int *n, double *a, int *lda, double *anorm, double *rcond, double *work, int *iwork, int *info);
void cgecon_(char *norm, int *n, float _Complex *a, int *lda, float *anorm, float *rcond, float _Complex *work, float *rwork, int *info);
void zgecon_(char *norm, int *n, double _Complex *a, int *lda, double *anorm, double *rcond, double _Complex *work, double *rwork, int *info);
void spocon_(char *uplo, int *n, float *a, int *lda, float *anorm, float *rcond, float *work, int *iwork, int *info);
void dpocon_(char *uplo, int *n, double *a, int *lda, double *anorm, double *rcond, double *work, int *iwork, int *info);
void sgebal_(char *job, int *n, float *a, int *lda, int *ilo, int *ihi, float *scale, int *info);
void dgebal_(char *job, int *n, double *a, int *lda, int *ilo, int *ihi, double *scale, int *info);
void cgebal_(char *job, int *n, float _Complex *a, int *lda, int *ilo, int *ihi, float *scale, int *info);
void zgebal_(char *job, int *n, double _Complex *a, int *lda, int *ilo, int *ihi, double *scale, int *info);
void sgebak_(char *job, char *side, int *n, int *ilo, int *ihi, float *scale, int *m, float *v, int *ldv, int *info);
void dgebak_(char *job, char *side, int *n, int *ilo, int *ihi, double *scale, int *m, double *v, int *ldv, int *info);
void cgebak_(char *job, char *side, int *n, int *ilo, int *ihi, float *scale, int *m, float _Complex *v, int *ldv, int *info);
void zgebak_(char *job, char *side, int *n, int *ilo, int *ihi, double *scale, int *m, double _Complex *v, int *ldv, int *info);
void sgbequ_(int *m, int *n, int *kl, int *ku, float *ab, int *ldab, float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);
void dgbequ_(int *m, int *n, int *kl, int *ku, double *ab, int *ldab, double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);
void cgbequ_(int *m, int *n, int *kl, int *ku, float _Complex *ab, int *ldab, float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);
void zgbequ_(int *m, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);
void sgeequ_(int *m, int *n, float *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);
void dgeequ_(int *m, int *n, double *a, int *lda, double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);
void cgeequ_(int *m, int *n, float _Complex *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);
void zgeequ_(int *m, int *n, double _Complex *a, int *lda, double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);
void sgetrf_(int *m, int *n, float *a, int *lda, int *ipiv, int *info);

#endif


