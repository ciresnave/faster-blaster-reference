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
void dlarfg_(int *n, double *alpha, double *x, int *incx, double *tau);
void slarfg_(int *n, float *alpha, float *x, int *incx, float *tau);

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
void csteqr_(char *compz, int *n, float *d, float *e, float _Complex *z, int *ldz, float *work, int *info);
void zsteqr_(char *compz, int *n, double *d, double *e, double _Complex *z, int *ldz, double *work, int *info);

/* Complex auxiliary function declarations */
void zlacgv_(int *n, double _Complex *x, int *incx);
void clacgv_(int *n, float _Complex *x, int *incx);


/* === Auto-generated no-underscore LAPACK C aliases === */
void cbdsqr(char * uplo, int * n, int * ncvt, int * nru, int * ncc, float * d, float * e, float _Complex * vt, int * ldvt, float _Complex * u, int * ldu, float _Complex * c, int * ldc, float * rwork, int * info);
void cgbcon(const char *norm, const int *n, const int *kl,
        const int *ku, const float _Complex *ab, const int *ldab, const int *ipiv,
        const float *anorm, float *rcond, float _Complex *work, int *iwork, int *info);
void cgbequ(int *m, int *n, int *kl, int *ku, float _Complex *ab, int *ldab, float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);
void cgbmvx();
void cgbrfs(char *trans, int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void cgbsv(int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *ldab, int *ipiv, float _Complex *b, int *ldb,
            int *info);
void cgbsvx(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs,
             float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb, int *ipiv,
             char *equed, float *r_vec, float *c_vec, float _Complex *b, int *ldb,
             float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr,
             float _Complex *work, float *rwork, int *iwork, int *info);
void cgbtrf(const int *m, const int *n, const int *kl, const int *ku, float _Complex *ab, const int *ldab, int *ipiv,
             int *info);
void cgbtrs(const char *trans, const int *n, const int *kl, const int *ku, const int *nrhs, const float _Complex *AB, const int *ldab, const int *ipiv, float _Complex *B, const int *ldb, int *info);
void cgebak(char *job, char *side, int *n, int *ilo, int *ihi, float *scale, int *m, float _Complex *v, int *ldv, int *info);
void cgebal(char *job, int *n, float _Complex *a, int *lda, int *ilo, int *ihi, float *scale, int *info);
void cgebd2(int * m, int * n, float _Complex * a, int * lda, float * d, float * e, float _Complex * tauq, float _Complex * taup, float _Complex * work, int * info);
void cgecon(char *norm, int *n, float _Complex *a, int *lda, float *anorm, float *rcond, float _Complex *work, float *rwork, int *info);
void cgeequ(int *m, int *n, float _Complex *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);
void cgeesx(char* jobvs, char* sort, void* select, char* sense, int* n, float _Complex* a, int* lda, int* sdim, float _Complex* w, float _Complex* vs, int* ldvs, float* rconde, float* rcondv, float _Complex* work, int* lwork, float* rwork, int* bwork, int* info);
void cgeevx(char *balanc, char *jobvl, char *jobvr, char *sense,
             int *n, float _Complex *a, int *lda, float _Complex *w,
             float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
             int *ilo, int *ihi, float *scale, float *abnrm, float *rconde,
             float *rcondv, float _Complex *work, int *lwork, float *rwork, int *info);
void cgehd2(int * n, int * ilo, int * ihi, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * info);
void cgehrd(int * n, int * ilo, int * ihi, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cgelq2(int * m, int * n, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * info);
void cgelqf(int * m, int * n, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cgels(char* trans, int* m, int* n, int* nrhs, float _Complex* a, int* lda, float _Complex* b, int* ldb, float _Complex* work, int* lwork, int* info);
void cgelsd(int* m, int* n, int* nrhs, float _Complex* a, int* lda, float _Complex* b, int* ldb, float* s, float* rcond, int* rank, float _Complex* work, int* lwork, float* rwork, int* iwork, int* info);
void cgelss(int* m, int* n, int* nrhs, float _Complex* a, int* lda, float _Complex* b, int* ldb, float* s, float* rcond, int* rank, float _Complex* work, int* lwork, float* rwork, int* info);
void cgeql2(int * m, int * n, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * info);
void cgeqlf(int * m, int * n, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cgeqp3(int * m, int * n, float _Complex * a, int * lda, int * jpvt, float _Complex * tau, float _Complex * work, int * lwork, float * rwork, int * info);
void cgeqpf(int * m, int * n, float _Complex * a, int * lda, int * jpvt, float _Complex * tau, float _Complex * work, float * rwork, int * info);
void cgerfs(char *trans, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void cgerq2(int * m, int * n, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * info);
void cgerqf(int * m, int * n, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cgesvx(char* fact, char* trans, int* n, int* nrhs, float _Complex* a, int* lda, float _Complex* af, int* ldaf, int* ipiv, char* equed, float* r, float* c, float _Complex* b, int* ldb, float _Complex* x, int* ldx, float* rcond, float* ferr, float* berr, float _Complex* work, float* rwork, int* info);
void cgges(char* jobvsl, char* jobvsr, char* sort, void* selctg, int* n, float _Complex* a, int* lda, float _Complex* b, int* ldb, int* sdim, float _Complex* alpha, float _Complex* beta, float _Complex* vsl, int* ldvsl, float _Complex* vsr, int* ldvsr, float _Complex* work, int* lwork, float* rwork, int* bwork, int* info);
void cggesx(char* jobvsl, char* jobvsr, char* sort, void* selctg, char* sense, int* n, float _Complex* a, int* lda, float _Complex* b, int* ldb, int* sdim, float _Complex* alpha, float _Complex* beta, float _Complex* vsl, int* ldvsl, float _Complex* vsr, int* ldvsr, float* rconde, float* rcondv, float _Complex* work, int* lwork, float* rwork, int* iwork, int* liwork, int* bwork, int* info);
void cggev(char* jobvl, char* jobvr, int* n, float _Complex* a, int* lda, float _Complex* b, int* ldb, float _Complex* alpha, float _Complex* beta, float _Complex* vl, int* ldvl, float _Complex* vr, int* ldvr, float _Complex* work, int* lwork, float* rwork, int* info);
void cggevx(char* balanc, char* jobvl, char* jobvr, char* sense, int* n, float _Complex* a, int* lda, float _Complex* b, int* ldb, float _Complex* alpha, float _Complex* beta, float _Complex* vl, int* ldvl, float _Complex* vr, int* ldvr, int* ilo, int* ihi, float* lscale, float* rscale, float* abnrm, float* bbnrm, float* rconde, float* rcondv, float _Complex* work, int* lwork, float* rwork, int* iwork, int* bwork, int* info);
void cggglm(int* n, int* m, int* p, float _Complex* a, int* lda, float _Complex* b, int* ldb, float _Complex* d, float _Complex* x, float _Complex* y, float _Complex* work, int* lwork, int* info);
void cgghrd(char * compq, char * compz, int * n, int * ilo, int * ihi, float _Complex * a, int * lda, float _Complex * b, int * ldb, float _Complex * q, int * ldq, float _Complex * z, int * ldz, int * info);
void cgglse(int* m, int* n, int* p, float _Complex* a, int* lda, float _Complex* b, int* ldb, float _Complex* c, float _Complex* d, float _Complex* x, float _Complex* work, int* lwork, int* info);
void cgtcon(const char *norm, const int *n, const float _Complex *dl,
        const float _Complex *d, const float _Complex *du, const float _Complex *du2, const int *ipiv,
        const float *anorm, float *rcond, float _Complex *work, int *info);
void cgtrfs_(char *trans, int *n, int *nrhs, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *dlf, float _Complex *df, float _Complex *duf, float _Complex *du2, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info); void cgtrfs(char *trans, int *n, int *nrhs, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *dlf, float _Complex *df, float _Complex *duf, float _Complex *du2, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void cgtsv(int *n, int *nrhs, float _Complex *dl, float _Complex *d, float _Complex *du,
            float _Complex *b, int *ldb, int *info);
void cgtsvx(char *fact, char *trans, int *n, int *nrhs, float _Complex *dl,
             float _Complex *d, float _Complex *du, float _Complex *dlf, float _Complex *df,
             float _Complex *duf, float _Complex *du2, int *ipiv, float _Complex *b, int *ldb,
             float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr,
             float _Complex *work, float *rwork, int *iwork, int *info);
void cgttrf(int *n, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *du2, int *ipiv, int *info);
void cgttrs(const char *trans, const int *n, const int *nrhs, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *du2, const int *ipiv, float _Complex *B, const int *ldb, int *info);
void chbev(char *jobz, char *uplo, int *n, int *kd, float _Complex *ab, int *ldab,
            float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork, int *info);
void chbevd(char *jobz, char *uplo, int *n, int *kd, float _Complex *ab, int *ldab,
             float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork,
             float *rwork, int *lrwork, int *iwork, int *liwork, int *info);
void chbevx(char *jobz, char *range, char *uplo, int *n, int *kd, float _Complex *ab, int *ldab,
             float _Complex *q, int *ldq, float *vl, float *vu, int *il, int *iu, float *abstol,
             int *m, float *w, float _Complex *z, int *ldz, float _Complex *work,
             float *rwork, int *iwork, int *ifail, int *info);
void chbgv(char *jobz, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab, float _Complex *bb,
            int *ldbb, float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork, int *info);
void chbgvd(char *jobz, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab, float _Complex *bb,
             int *ldbb, float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork,
             int *lrwork, int *iwork, int *liwork, int *info);
void chbgvx(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab,
             float _Complex *bb, int *ldbb, float _Complex *q, int *ldq, float *vl, float *vu, int *il, int *iu,
             float *abstol, int *m, float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork,
             int *iwork, int *ifail, int *info);
void chbtrf(char * uplo, int * n, int * kd, float _Complex * ab, int * ldab, int * info);
void checon(char * uplo, int * n, float _Complex * a, int * lda, int * ipiv, float * anorm, float * rcond, float _Complex * work, int * info);
void cheevr(char *jobz, char *range, char *uplo, int *n, float _Complex *a, int *lda,
             float *vl, float *vu, int *il, int *iu, float *abstol,
             int *m, float *w, float _Complex *z, int *ldz, int *isuppz,
             float _Complex *work, int *lwork, float *rwork, int *lrwork,
             int *iwork, int *liwork, int *info);
void chegst(int * itype, char * uplo, int * n, float _Complex * a, int * lda, const float _Complex * b, int * ldb, int * info);
void cherfs(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void chesv(char *uplo, int *n, int *nrhs, _Complex float *a, int *lda,
            int *ipiv, _Complex float *b, int *ldb, _Complex float *work, int *lwork, int *info);
void chetrf(char * uplo, int * n, float _Complex * a, int * lda, int * ipiv, float _Complex * work, int * lwork, int * info);
void chetri(char *uplo, int *n, float _Complex *a, int *lda, int *ipiv, float _Complex *work, int *info);
void chetrs(char * uplo, int * n, int * nrhs, float _Complex * a, int * lda, int * ipiv, float _Complex * b, int * ldb, int * info);
void chpcon(char *uplo, int *n, float _Complex *ap, int *ipiv, float *anorm, float *rcond, float _Complex *work, float *rwork, int *info);
void chpev(int *n, float _Complex *a, int *lda, int *info);
void chpevd(int *n, float _Complex *a, int *lda, int *info);
void chpevx(int *n, float _Complex *a, int *lda, int *info);
void chpgv(int *n, float _Complex *a, int *lda, int *info);
void chpgvd(int *n, float _Complex *a, int *lda, int *info);
void chpgvx(int *n, float _Complex *a, int *lda, int *info);
void chpr2(const char *uplo, const int *n, const float _Complex *alpha, const float _Complex *x, const int *incx,
            const float _Complex *y, const int *incy, float _Complex *ap);
void chprfs(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void chpsv(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb, int *info);
void chptrf(char *uplo, int *n, float _Complex *ap, int *ipiv, int *info);
void chptri(char *uplo, int *n, float _Complex *ap, int *ipiv, float _Complex *work, int *info);
void chptrs(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb, int *info);
void clabrd(int * m, int * n, int * nb, float _Complex * a, int * lda, float * d, float * e, float _Complex * tauq, float _Complex * taup, float _Complex * x, int * ldx, float _Complex * y, int * ldy);
void cpbcon(const char *uplo, const int *n, const int *kd,
        const float _Complex *ab, const int *ldab, const float *anorm, float *rcond,
        float _Complex *work, int *iwork, int *info);
void cpbequ(const char *uplo, const int *n, const int *kd,
        const float _Complex *ab, const int *ldab, float *s, float *scond, float *amax, int *info);
void cpbrfs_(char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info); void cpbrfs(char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void cpbsv(char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *b, int *ldb,
            int *info);
void cpbsvx(char* fact, char* uplo, int* n, int* kd, int* nrhs, float _Complex* ab, int* ldab, float _Complex* afb, int* ldafb, char* equed, float* s, float _Complex* b, int* ldb, float _Complex* x, int* ldx, float* rcond, float* ferr, float* berr, float _Complex* work, float* rwork, int* info);
void cpbtrf(const char *uplo, const int *n, const int *kd, float _Complex *ab, const int *ldab, int *info);
void cpbtrs(const char *uplo, const int *n, const int *kd, const int *nrhs, const float _Complex *ab, const int *ldab,
             float _Complex *b, const int *ldb, int *info);
void cpocon(char * uplo, int * n, float _Complex * a, int * lda, float * anorm, float * rcond, float _Complex * work, float * rwork, int * info);
void cpoequ(const int *n, const float _Complex *a, const int *lda,
        float *s, float *scond, float *amax, int *info);
void cporfs(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void cposv(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, int *info);
void cposvx(char* fact, char* uplo, int* n, int* nrhs, float _Complex* a, int* lda, float _Complex* af, int* ldaf, char* equed, float* s, float _Complex* b, int* ldb, float _Complex* x, int* ldx, float* rcond, float* ferr, float* berr, float _Complex* work, float* rwork, int* info);
void cppcon(char *uplo, int *n, float _Complex *ap, float *anorm, float *rcond, float _Complex *work, float *rwork, int *info);
void cppequ(const char *uplo, const int *n, const float _Complex *ap,
        float *s, float *scond, float *amax, int *info);
void cpprfs(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void cppsv(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *b, int *ldb, int *info);
void cppsvx(char* fact, char* uplo, int* n, int* nrhs, float _Complex* ap, float _Complex* afp, char* equed, float* s, float _Complex* b, int* ldb, float _Complex* x, int* ldx, float* rcond, float* ferr, float* berr, float _Complex* work, float* rwork, int* info);
void cpptrf(const char *uplo, const int *n, float _Complex *ap, int *info);
void cpptri(const char *uplo, const int *n, float _Complex *ap, int *info);
void cpptrs(const char *uplo, const int *n, const int *nrhs, const float _Complex *ap, float _Complex *b,
             const int *ldb, int *info);
void cptcon(const int *n, const float *d, const float _Complex *e,
        const float *anorm, float *rcond, float *work, int *info);
void cptrfs_(char *uplo, int *n, int *nrhs, float *d, float _Complex *e, float *df, float _Complex *ef, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info); void cptrfs(char *uplo, int *n, int *nrhs, float *d, float _Complex *e, float *df, float _Complex *ef, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void cptsv(int *n, int *nrhs, float *d, float _Complex *e, float _Complex *b, int *ldb, int *info);
void cptsvx(char *fact, int *n, int *nrhs, float *d, float _Complex *e,
             float *df, float _Complex *ef, float _Complex *b, int *ldb,
             float _Complex *x, int *ldx, float *rcond, float *ferr,
             float *berr, float _Complex *work, int *info);
void cpttrf(int *n, float *d, float _Complex *e, int *info);
void cpttrs(const char *uplo, const int *n, const int *nrhs, const float *d, const float _Complex *e, float _Complex *B, const int *ldb, int *info);
void cspcon(char *uplo, int *n, float _Complex *ap, int *ipiv, float *anorm, float *rcond, float _Complex *work, int *info);
void cspsv(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb, int *info);
void csptrf(char *uplo, int *n, float _Complex *ap, int *ipiv, int *info);
void csptri(char *uplo, int *n, float _Complex *ap, int *ipiv, float _Complex *work, int *info);
void csptrs(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb, int *info);
void cstedc(char * compz, int * n, float * d, float * e, float _Complex * z, int * ldz, float _Complex * work, int * lwork, float * rwork, int * lrwork, int * iwork, int * liwork, int * info);
void cstegr(char * jobz, char * range, int * n, float * d, float * e, float * vl, float * vu, int * il, int * iu, float * abstol, int * m, float * w, float _Complex * z, int * ldz, int * isuppz, float * work, int * lwork, int * iwork, int * liwork, int * info);
void cstein(int * n, const float * d, const float * e, int * m, const float * w, const int * iblock, const int * isplit, float _Complex * z, int * ldz, float * work, int * iwork, int * ifail, int * info);
void csycon(char * uplo, int * n, float _Complex * a, int * lda, int * ipiv, float * anorm, float * rcond, float _Complex * work, int * info);
void csygst(int * itype, char * uplo, int * n, float _Complex * a, int * lda, const float _Complex * b, int * ldb, int * info);
void csyrfs(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void csysv(char* uplo, int* n, int* nrhs, float _Complex* a, int* lda, int* ipiv, float _Complex* b, int* ldb, float _Complex* work, int* lwork, int* info);
void csytrd(char * uplo, int * n, float _Complex * a, int * lda, float _Complex * d, float _Complex * e, float _Complex * tau, float _Complex * work, int * lwork, int * info);
void csytrf(char * uplo, int * n, float _Complex * a, int * lda, int * ipiv, float _Complex * work, int * lwork, int * info);
void csytri(char * uplo, int * n, float _Complex * a, int * lda, const int * ipiv, float _Complex * work, int * info);
void csytri2(char * uplo, int * n, float _Complex * a, int * lda, const int * ipiv, float _Complex * work, int * lwork, int * info);
void csytrs(char * uplo, int * n, int * nrhs, float _Complex * a, int * lda, int * ipiv, float _Complex * b, int * ldb, int * info);
void ctbcon(char * norm, char * uplo, char * diag, int * n, int * kd, float _Complex * ab, int * ldab, float * rcond, float _Complex * work, float * rwork, int * info);
void ctbrfs(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void ctbtrs(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *b, int *ldb, int *info);
void ctgevc(char * side, char * howmny, int * select, int * n, const float _Complex * s, int * lds, const float _Complex * p, int * ldp, float _Complex * vl, int * ldvl, float _Complex * vr, int * ldvr, int * mm, int * m, float _Complex * work, float * rwork, int * info);
void ctgexc(int * wantq, int * wantz, int * n, float _Complex * a, int * lda, float _Complex * b, int * ldb, float _Complex * q, int * ldq, float _Complex * z, int * ldz, int * ifst, int * ilst, int * info);
void ctgsen(int * ijob, int * wantq, int * wantz, int * select, int * n, float _Complex * a, int * lda, float _Complex * b, int * ldb, float _Complex * alpha, float _Complex * beta, float _Complex * q, int * ldq, float _Complex * z, int * ldz, int * m, float * pl, float * pr, float * dif, float _Complex * work, int * lwork, int * iwork, int * liwork, int * info);
void ctgsja(char * jobu, char * jobv, char * jobq, int * m, int * p, int * n, int * k, int * l, float _Complex * a, int * lda, float _Complex * b, int * ldb, float * tola, float * tolb, float * alpha, float * beta, float _Complex * u, int * ldu, float _Complex * v, int * ldv, float _Complex * q, int * ldq, float _Complex * work, int * ncycle, int * info);
void ctgsna(char * job, char * howmny, int * select, int * n, const float _Complex * a, int * lda, const float _Complex * b, int * ldb, const float _Complex * vl, int * ldvl, const float _Complex * vr, int * ldvr, float * s, float * dif, int * mm, int * m, float _Complex * work, int * lwork, int * iwork, int * info);
void ctgsy2(char * trans, int * ijob, int * m, int * n, const float _Complex * a, int * lda, const float _Complex * b, int * ldb, float _Complex * c, int * ldc, const float _Complex * d, int * ldd, const float _Complex * e, int * lde, float _Complex * f, int * ldf, float * scale, float * rdsum, float * rdscal, int * info);
void ctgsyl(char * trans, int * ijob, int * m, int * n, const float _Complex * a, int * lda, const float _Complex * b, int * ldb, float _Complex * c, int * ldc, const float _Complex * d, int * ldd, const float _Complex * e, int * lde, float _Complex * f, int * ldf, float * scale, float * dif, float _Complex * work, int * lwork, int * iwork, int * info);
void ctpcon(char * norm, char * uplo, char * diag, int * n, float _Complex * ap, float * rcond, float _Complex * work, float * rwork, int * info);
void ctptri(const char *uplo, const char *diag, const int *n, float _Complex *ap, int *info);
void ctptrs(char *uplo, char *trans, char *diag, int *n, int *nrhs, float _Complex *ap, float _Complex *b, int *ldb, int *info);
void ctrcon(char *norm, char *uplo, char *diag, int *n, float _Complex *a, int *lda, float *rcond, float _Complex *work, int *info);
void ctrevc(char * side, char * howmny, int * select, int * n, const float _Complex * t, int * ldt, float _Complex * vl, int * ldvl, float _Complex * vr, int * ldvr, int * mm, int * m, float _Complex * work, float * rwork, int * info);
void ctrrfs(char *uplo, char *trans, char *diag, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void ctzrzf(int * m, int * n, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cung2l(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * info);
void cungbr(char * vect, int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cunghr(int * n, int * ilo, int * ihi, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cungl2(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * info);
void cunglq(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cungql(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cungqr(int * m, int * n, int * k, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cungr2(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * info);
void cungrq(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cungtr(char * uplo, int * n, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cunmlq(char * side, char * trans, int * m, int * n, int * k, const float _Complex * a, int * lda, const float _Complex * tau, float _Complex * c, int * ldc, float _Complex * work, int * lwork, int * info);
void cunmql(char * side, char * trans, int * m, int * n, int * k, const float _Complex * a, int * lda, const float _Complex * tau, float _Complex * c, int * ldc, float _Complex * work, int * lwork, int * info);
void cunmqr(char * side, char * trans, int * m, int * n, int * k, float _Complex * a, int * lda, float _Complex * tau, float _Complex * c, int * ldc, float _Complex * work, int * lwork, int * info);
void cunmr3(char * side, char * trans, int * m, int * n, int * k, int * l, const float _Complex * a, int * lda, const float _Complex * tau, float _Complex * c, int * ldc, float _Complex * work, int * info);
void cunmrq(char * side, char * trans, int * m, int * n, int * k, const float _Complex * a, int * lda, const float _Complex * tau, float _Complex * c, int * ldc, float _Complex * work, int * lwork, int * info);
void cunmrz(char * side, char * trans, int * m, int * n, int * k, int * l, const float _Complex * a, int * lda, const float _Complex * tau, float _Complex * c, int * ldc, float _Complex * work, int * lwork, int * info);
void dbdsdc(char * uplo, char * compq, int * n, double * d, double * e, double * u, int * ldu, double * vt, int * ldvt, double * q, int * iq, double * work, int * iwork, int * info);
void dgbequ(int *m, int *n, int *kl, int *ku, double *ab, int *ldab, double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);
void dgebak(char *job, char *side, int *n, int *ilo, int *ihi, double *scale, int *m, double *v, int *ldv, int *info);
void dgebal(char *job, int *n, double *a, int *lda, int *ilo, int *ihi, double *scale, int *info);
void dgebd2(int * m, int * n, double * a, int * lda, double * d, double * e, double * tauq, double * taup, double * work, int * info);
void dgebrd(int *m, int *n, double *a, int *lda, double *d, double *e,
             double *tauq, double *taup, double *work, int *lwork, int *info);
void dgeesx();
void dgeevx();
void dgehd2(int * n, int * ilo, int * ihi, double * a, int * lda, double * tau, double * work, int * info);
void dgelq2(int *m, int *n, double *A, int *lda, double *tau, double *work, int *info);
void dgelsd(int* m, int* n, int* nrhs, double* a, int* lda, double* b, int* ldb, double* s, double* rcond, int* rank, double* work, int* lwork, int* iwork, int* info);
void dgelss(int* m, int* n, int* nrhs, double* a, int* lda, double* b, int* ldb, double* s, double* rcond, int* rank, double* work, int* lwork, int* info);
void dgeql2(int *m, int *n, double *A, int *lda, double *tau, double *work, int *info);
void dgerq2(int *m, int *n, double *A, int *lda, double *tau, double *work, int *info);
void dgesdd(char* jobz, int* m, int* n, double* a, int* lda, double* s, double* u, int* ldu, double* vt, int* ldvt, double* work, int* lwork, int* iwork, int* info);
void dgges(char* jobvsl, char* jobvsr, char* sort, void* selctg, int* n, double* a, int* lda, double* b, int* ldb, int* sdim, double* alphar, double* alphai, double* beta, double* vsl, int* ldvsl, double* vsr, int* ldvsr, double* work, int* lwork, int* bwork, int* info);
void dggglm(int* n, int* m, int* p, double* a, int* lda, double* b, int* ldb, double* d, double* x, double* y, double* work, int* lwork, int* info);
void dgghrd(char * compq, char * compz, int * n, int * ilo, int * ihi, double * a, int * lda, double * b, int * ldb, double * q, int * ldq, double * z, int * ldz, int * info);
void dgglse(int* m, int* n, int* p, double* a, int* lda, double* b, int* ldb, double* c, double* d, double* x, double* work, int* lwork, int* info);
void dhbmv(const char *uplo, const int *n, const int *k, const double *alpha,
            const double *a, const int *lda, const double *x, const int *incx,
            const double *beta, double *y, const int *incy);
void dhseqr(char *job, char *compz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *w, double *z, int *ldz, double *work, int *lwork, int *info);
void dlabrd(int * m, int * n, int * nb, double * a, int * lda, double * d, double * e, double * tauq, double * taup, double * x, int * ldx, double * y, int * ldy);
void dlarrf();
void dlasq1();
void dlasq2();
void dlasq3();
void dorg2l(int * m, int * n, int * k, double * a, int * lda, const double * tau, double * work, int * info);
void dorgl2(int * m, int * n, int * k, double * a, int * lda, const double * tau, double * work, int * info);
void dorglq(int *m, int *n, int *k, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
void dorgr2(int * m, int * n, int * k, double * a, int * lda, const double * tau, double * work, int * info);
void dormr3(char * side, char * trans, int * m, int * n, int * k, int * l, const double * a, int * lda, const double * tau, double * c, int * ldc, double * work, int * info);
void dormrz(char * side, char * trans, int * m, int * n, int * k, int * l, const double * a, int * lda, const double * tau, double * c, int * ldc, double * work, int * lwork, int * info);
void dpbcon(const char *uplo, const int *n, const int *kd,
        const double *ab, const int *ldab, const double *anorm, double *rcond,
        double *work, int *iwork, int *info);
void dpbequ(const char *uplo, const int *n, const int *kd,
        const double *ab, const int *ldab, double *s, double *scond, double *amax, int *info);
void dpbrfs_(char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *afb, int *ldafb, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info); void dpbrfs(char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *afb, int *ldafb, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);
void dpbsv(char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *b, int *ldb, int *info);
void dpbsvx(char* fact, char* uplo, int* n, int* kd, int* nrhs, double* ab, int* ldab, double* afb, int* ldafb, char* equed, double* s, double* b, int* ldb, double* x, int* ldx, double* rcond, double* ferr, double* berr, double* work, int* iwork, int* info);
void dpbtrf(const char *uplo, const int *n, const int *kd, double *ab, const int *ldab, int *info);
void dpbtrs(const char *uplo, const int *n, const int *kd, const int *nrhs, const double *ab, const int *ldab,
             double *b, const int *ldb, int *info);
void dposv(char *uplo, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, int *info);
void dpotri(char *uplo, int *n, double *a, int *lda, int *info);
void dppcon(const char *uplo, const int *n, const double *ap,
        const double *anorm, double *rcond, double *work, int *iwork, int *info);
void dppequ(const char *uplo, const int *n, const double *ap,
        double *s, double *scond, double *amax, int *info);
void dpprfs(char *uplo, int *n, int *nrhs, double *ap, double *afp, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);
void dppsv(char *uplo, int *n, int *nrhs, double *ap, double *b, int *ldb, int *info);
void dppsvx(char* fact, char* uplo, int* n, int* nrhs, double* ap, double* afp, char* equed, double* s, double* b, int* ldb, double* x, int* ldx, double* rcond, double* ferr, double* berr, double* work, int* iwork, int* info);
void dpptrf(const char *uplo, const int *n, double *ap, int *info);
void dpptri(const char *uplo, const int *n, double *ap, int *info);
void dpptrs(const char *uplo, const int *n, const int *nrhs, const double *ap, double *b, const int *ldb, int *info);
void dptcon(const int *n, const double *d, const double *e,
        const double *anorm, double *rcond, double *work, int *info);
void dptsv(int *n, int *nrhs, double *d, double *e, double *b, int *ldb, int *info);
void dptsvx(char *fact, int *n, int *nrhs, double *d, double *e,
             double *df, double *ef, double *b, int *ldb, double *x, int *ldx,
             double *rcond, double *ferr, double *berr, double *work, int *info);
void dsbev(char *jobz, char *uplo, int *n, int *kd, double *ab, int *ldab,
            double *w, double *z, int *ldz, double *work, int *info);
void dsbevd(char* jobz, char* uplo, int* n, int* kd, double* ab, int* ldab, double* w, double* z, int* ldz, double* work, int* lwork, int* iwork, int* liwork, int* info);
void dsbevx(char* jobz, char* range, char* uplo, int* n, int* kd, double* ab, int* ldab, double* q, int* ldq, double* vl, double* vu, int* il, int* iu, double* abstol, int* m, double* w, double* z, int* ldz, double* work, int* iwork, int* ifail, int* info);
void dsbgv(char *jobz, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb, int *ldbb, double *w,
            double *z, int *ldz, double *work, int *info);
void dsbgvd(char *jobz, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb, int *ldbb, double *w,
             double *z, int *ldz, double *work, int *lwork, int *iwork, int *liwork, int *info);
void dsbgvx(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb,
             int *ldbb, double *q, int *ldq, double *vl, double *vu, int *il, int *iu, double *abstol, int *m,
             double *w, double *z, int *ldz, double *work, int *iwork, int *ifail, int *info);
void dsbtrf(char * uplo, int * n, int * kd, double * ab, int * ldab, int * info);
void dspcon(char * uplo, int * n, const double * ap, const int * ipiv, double * anorm, double * rcond, double * work, int * iwork, int * info);
void dspev(char *jobz, char *uplo, int *n, double *ap, double *w, double *z, int *ldz, double *work, int *info);
void dspevd(char *jobz, char *uplo, int *n, double *ap, double *w, double *z, int *ldz, double *work, int *lwork, int *iwork, int *liwork, int *info);
void dspevx(char *jobz, char *range, char *uplo, int *n, double *ap, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double *z, int *ldz, double *work, int *iwork, int *ifail, int *info);
void dspgv(int *itype, char *jobz, char *uplo, int *n, double *ap, double *bp, double *w, double *z, int *ldz, double *work, int *info);
void dspgvd(int *itype, char *jobz, char *uplo, int *n, double *ap, double *bp, double *w, double *z, int *ldz, double *work, int *lwork, int *iwork, int *liwork, int *info);
void dspgvx(int *itype, char *jobz, char *range, char *uplo, int *n, double *ap, double *bp, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double *z, int *ldz, double *work, int *iwork, int *ifail, int *info);
void dspsv(char *uplo, int *n, int *nrhs, double *ap, int *ipiv, double *b, int *ldb, int *info);
void dspsvx(char *fact, char *uplo, int *n, int *nrhs, double *ap, double *afp, int *ipiv, double *b, int *ldb,
             double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info);
void dstegr(char * jobz, char * range, int * n, double * d, double * e, double * vl, double * vu, int * il, int * iu, double * abstol, int * m, double * w, double * z, int * ldz, int * isuppz, double * work, int * lwork, int * iwork, int * liwork, int * info);
void dstevd();
void dstevr(char * jobz, char * range, int * n, double * d, double * e, double * vl, double * vu, int * il, int * iu, double * abstol, int * m, double * w, double * z, int * ldz, int * isuppz, double * work, int * lwork, int * iwork, int * liwork, int * info);
void dstevx();
void dsycon(char * uplo, int * n, double * a, int * lda, int * ipiv, double * anorm, double * rcond, double * work, int * iwork, int * info);
void dsyevd(char *jobz, char *uplo, int *n, double *a, int *lda,
             double *w, double *work, int *lwork, int *iwork, int *liwork, int *info);
void dsyevr(char *jobz, char *range, char *uplo, int *n, double *a, int *lda,
             double *vl, double *vu, int *il, int *iu, double *abstol,
             int *m, double *w, double *z, int *ldz, int *isuppz, double *work, int *lwork,
             int *iwork, int *liwork, int *info);
void dsyevx(char *jobz, char *range, char *uplo, int *n, double *a, int *lda,
             double *vl, double *vu, int *il, int *iu, double *abstol,
             int *m, double *w, double *z, int *ldz, double *work, int *lwork,
             int *iwork, int *ifail, int *info);
void dsygst(int * itype, char * uplo, int * n, double * a, int * lda, const double * b, int * ldb, int * info);
void dsygv(int* itype, char* jobz, char* uplo, int* n, double* a, int* lda, double* b, int* ldb, double* w, double* work, int* lwork, int* info);
void dsygvd(int* itype, char* jobz, char* uplo, int* n, double* a, int* lda, double* b, int* ldb, double* w, double* work, int* lwork, int* iwork, int* liwork, int* info);
void dsygvx(int* itype, char* jobz, char* range, char* uplo, int* n, double* a, int* lda, double* b, int* ldb, double* vl, double* vu, int* il, int* iu, double* abstol, int* m, double* w, double* z, int* ldz, double* work, int* lwork, int* iwork, int* ifail, int* info);
void dsysv(char *uplo, int *n, int *nrhs, double *a, int *lda,
            int *ipiv, double *b, int *ldb, double *work, int *lwork, int *info);
void dsysvx(char *fact, char *uplo, int *n, int *nrhs,
             double *a, int *lda, double *af, int *ldaf, int *ipiv,
             double *b, int *ldb, double *x, int *ldx,
             double *rcond, double *ferr, double *berr,
             double *work, int *lwork, int *iwork, int *info);
void dtbcon(char *norm, char *uplo, char *diag, int *n, int *kd, double *ab, int *ldab, double *rcond, double *work, int *iwork, int *info);
void dtbrfs(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);
void dtbsv(const char *uplo, const char *trans, const char *diag,
            const int *n, const int *k, const double *a, const int *lda,
            double *x, const int *incx);
void dtbtrs(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *b, int *ldb, int *info);
void dtgevc(char * side, char * howmny, int * select, int * n, const double * s, int * lds, const double * p, int * ldp, double * vl, int * ldvl, double * vr, int * ldvr, int * mm, int * m, double * work, int * info);
void dtgexc(int * wantq, int * wantz, int * n, double * a, int * lda, double * b, int * ldb, double * q, int * ldq, double * z, int * ldz, int * ifst, int * ilst, double * work, int * lwork, int * info);
void dtgsen(int * ijob, int * wantq, int * wantz, int * select, int * n, double * a, int * lda, double * b, int * ldb, double * alphar, double * alphai, double * beta, double * q, int * ldq, double * z, int * ldz, int * m, double * pl, double * pr, double * dif, double * work, int * lwork, int * iwork, int * liwork, int * info);
void dtgsja(char * jobu, char * jobv, char * jobq, int * m, int * p, int * n, int * k, int * l, double * a, int * lda, double * b, int * ldb, double * tola, double * tolb, double * alpha, double * beta, double * u, int * ldu, double * v, int * ldv, double * q, int * ldq, double * work, int * ncycle, int * info);
void dtgsna(char * job, char * howmny, int * select, int * n, const double * a, int * lda, const double * b, int * ldb, const double * vl, int * ldvl, const double * vr, int * ldvr, double * s, double * dif, int * mm, int * m, double * work, int * lwork, int * iwork, int * info);
void dtgsy2(char * trans, int * ijob, int * m, int * n, const double * a, int * lda, const double * b, int * ldb, double * c, int * ldc, const double * d, int * ldd, const double * e, int * lde, double * f, int * ldf, double * scale, double * rdsum, double * rdscal, int * iwork, int * pq, int * info);
void dtgsyl(char * trans, int * ijob, int * m, int * n, const double * a, int * lda, const double * b, int * ldb, double * c, int * ldc, const double * d, int * ldd, const double * e, int * lde, double * f, int * ldf, double * scale, double * dif, double * work, int * lwork, int * iwork, int * info);
void dtpcon(char *norm, char *uplo, char *diag, int *n, double *ap, double *rcond, double *work, int *iwork, int *info);
void dtptri(const char *uplo, const char *diag, const int *n, double *ap, int *info);
void dtptrs(char *uplo, char *trans, char *diag, int *n, int *nrhs, double *ap, double *b, int *ldb, int *info);
void dtrcon(char *norm, char *uplo, char *diag, int *n, double *a, int *lda, double *rcond, double *work, int *iwork, int *info);
void dtrevc(char * side, char * howmny, int * select, int * n, const double * t, int * ldt, double * vl, int * ldvl, double * vr, int * ldvr, int * mm, int * m, double * work, int * info);
void dtrrfs(char *uplo, char *trans, char *diag, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);
void dtrsm(char *side, char *uplo, char *transa, char *diag,
            int *m, int *n,
            double *alpha, const double *a, int *lda,
            double *b, int *ldb);
void dtzrzf(int * m, int * n, double * a, int * lda, double * tau, double * work, int * lwork, int * info);
void sbdsdc(char * uplo, char * compq, int * n, float * d, float * e, float * u, int * ldu, float * vt, int * ldvt, float * q, int * iq, float * work, int * iwork, int * info);
void sgbequ(int *m, int *n, int *kl, int *ku, float *ab, int *ldab, float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);
void sgebak(char *job, char *side, int *n, int *ilo, int *ihi, float *scale, int *m, float *v, int *ldv, int *info);
void sgebal(char *job, int *n, float *a, int *lda, int *ilo, int *ihi, float *scale, int *info);
void sgebd2(int * m, int * n, float * a, int * lda, float * d, float * e, float * tauq, float * taup, float * work, int * info);
void sgebrd(int *m, int *n, float *a, int *lda, float *d, float *e,
             float *tauq, float *taup, float *work, int *lwork, int *info);
void sgecon(char *norm, int *n, float *a, int *lda, float *anorm, float *rcond, float *work, int *iwork, int *info);
void sgeesx();
void sgeevx();
void sgehd2(int * n, int * ilo, int * ihi, float * a, int * lda, float * tau, float * work, int * info);
void sgelq2(int *m, int *n, float *A, int *lda, float *tau, float *work, int *info);
void sgelsd(int* m, int* n, int* nrhs, float* a, int* lda, float* b, int* ldb, float* s, float* rcond, int* rank, float* work, int* lwork, int* iwork, int* info);
void sgelss(int* m, int* n, int* nrhs, float* a, int* lda, float* b, int* ldb, float* s, float* rcond, int* rank, float* work, int* lwork, int* info);
void sgeql2(int *m, int *n, float *A, int *lda, float *tau, float *work, int *info);
void sgerq2(int *m, int *n, float *A, int *lda, float *tau, float *work, int *info);
void sgesdd(char* jobz, int* m, int* n, float* a, int* lda, float* s, float* u, int* ldu, float* vt, int* ldvt, float* work, int* lwork, int* iwork, int* info);
void sgges(char* jobvsl, char* jobvsr, char* sort, void* selctg, int* n, float* a, int* lda, float* b, int* ldb, int* sdim, float* alphar, float* alphai, float* beta, float* vsl, int* ldvsl, float* vsr, int* ldvsr, float* work, int* lwork, int* bwork, int* info);
void sggglm(int* n, int* m, int* p, float* a, int* lda, float* b, int* ldb, float* d, float* x, float* y, float* work, int* lwork, int* info);
void sgghrd(char * compq, char * compz, int * n, int * ilo, int * ihi, float * a, int * lda, float * b, int * ldb, float * q, int * ldq, float * z, int * ldz, int * info);
void sgglse(int* m, int* n, int* p, float* a, int* lda, float* b, int* ldb, float* c, float* d, float* x, float* work, int* lwork, int* info);
void shbmv(const char *uplo, const int *n, const int *k, const float *alpha,
            const float *a, const int *lda, const float *x, const int *incx,
            const float *beta, float *y, const int *incy);
void shseqr(char *job, char *compz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *w, float *z, int *ldz, float *work, int *lwork, int *info);
void slabrd(int * m, int * n, int * nb, float * a, int * lda, float * d, float * e, float * tauq, float * taup, float * x, int * ldx, float * y, int * ldy);
void slarrf();
void slasq1();
void slasq2();
void slasq3();
void sorg2l(int * m, int * n, int * k, float * a, int * lda, const float * tau, float * work, int * info);
void sorgl2(int * m, int * n, int * k, float * a, int * lda, const float * tau, float * work, int * info);
void sorglq(int *m, int *n, int *k, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
void sorgr2(int * m, int * n, int * k, float * a, int * lda, const float * tau, float * work, int * info);
void sormr3(char * side, char * trans, int * m, int * n, int * k, int * l, const float * a, int * lda, const float * tau, float * c, int * ldc, float * work, int * info);
void sormrz(char * side, char * trans, int * m, int * n, int * k, int * l, const float * a, int * lda, const float * tau, float * c, int * ldc, float * work, int * lwork, int * info);
void spbcon(const char *uplo, const int *n, const int *kd,
        const float *ab, const int *ldab, const float *anorm, float *rcond,
        float *work, int *iwork, int *info);
void spbequ(const char *uplo, const int *n, const int *kd,
        const float *ab, const int *ldab, float *s, float *scond, float *amax, int *info);
void spbrfs_(char *uplo, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info); void spbrfs(char *uplo, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
void spbsv(char *uplo, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *b, int *ldb, int *info);
void spbsvx(char* fact, char* uplo, int* n, int* kd, int* nrhs, float* ab, int* ldab, float* afb, int* ldafb, char* equed, float* s, float* b, int* ldb, float* x, int* ldx, float* rcond, float* ferr, float* berr, float* work, int* iwork, int* info);
void spbtrf(const char *uplo, const int *n, const int *kd, float *ab, const int *ldab, int *info);
void spbtrs(const char *uplo, const int *n, const int *kd, const int *nrhs, const float *ab, const int *ldab, float *b,
             const int *ldb, int *info);
void spocon(char *uplo, int *n, float *a, int *lda, float *anorm, float *rcond, float *work, int *iwork, int *info);
void sporfs(char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
void sposv(char *uplo, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, int *info);
void spotri(char *uplo, int *n, float *a, int *lda, int *info);
void sppcon(const char *uplo, const int *n, const float *ap,
        const float *anorm, float *rcond, float *work, int *iwork, int *info);
void sppequ(const char *uplo, const int *n, const float *ap,
        float *s, float *scond, float *amax, int *info);
void spprfs(char *uplo, int *n, int *nrhs, float *ap, float *afp, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
void sppsv(char *uplo, int *n, int *nrhs, float *ap, float *b, int *ldb, int *info);
void sppsvx(char* fact, char* uplo, int* n, int* nrhs, float* ap, float* afp, char* equed, float* s, float* b, int* ldb, float* x, int* ldx, float* rcond, float* ferr, float* berr, float* work, int* iwork, int* info);
void spptrf(const char *uplo, const int *n, float *ap, int *info);
void spptri(const char *uplo, const int *n, float *ap, int *info);
void spptrs(const char *uplo, const int *n, const int *nrhs, const float *ap, float *b, const int *ldb, int *info);
void sptcon(const int *n, const float *d, const float *e,
        const float *anorm, float *rcond, float *work, int *info);
void spteqr(char * compz, int * n, float * d, float * e, float * z, int * ldz, float * work, int * info);
void sptsv(int *n, int *nrhs, float *d, float *e, float *b, int *ldb, int *info);
void sptsvx(char *fact, int *n, int *nrhs, float *d, float *e,
             float *df, float *ef, float *b, int *ldb, float *x, int *ldx,
             float *rcond, float *ferr, float *berr, float *work, int *info);
void ssbev(char *jobz, char *uplo, int *n, int *kd, float *ab, int *ldab,
            float *w, float *z, int *ldz, float *work, int *info);
void ssbevd(char* jobz, char* uplo, int* n, int* kd, float* ab, int* ldab, float* w, float* z, int* ldz, float* work, int* lwork, int* iwork, int* liwork, int* info);
void ssbevx(char* jobz, char* range, char* uplo, int* n, int* kd, float* ab, int* ldab, float* q, int* ldq, float* vl, float* vu, int* il, int* iu, float* abstol, int* m, float* w, float* z, int* ldz, float* work, int* iwork, int* ifail, int* info);
void ssbgv(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb, float *w,
            float *z, int *ldz, float *work, int *info);
void ssbgvd(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb, float *w,
             float *z, int *ldz, float *work, int *lwork, int *iwork, int *liwork, int *info);
void ssbgvx(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb,
             float *q, int *ldq, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z,
             int *ldz, float *work, int *iwork, int *ifail, int *info);
void ssbtrf(char * uplo, int * n, int * kd, float * ab, int * ldab, int * info);
void sspcon(char * uplo, int * n, const float * ap, const int * ipiv, float * anorm, float * rcond, float * work, int * iwork, int * info);
void sspev(char *jobz, char *uplo, int *n, float *ap, float *w, float *z, int *ldz, float *work, int *info);
void sspevd(char *jobz, char *uplo, int *n, float *ap, float *w, float *z, int *ldz, float *work, int *lwork, int *iwork, int *liwork, int *info);
void sspevx(char *jobz, char *range, char *uplo, int *n, float *ap, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z, int *ldz, float *work, int *iwork, int *ifail, int *info);
void sspgv(int *itype, char *jobz, char *uplo, int *n, float *ap, float *bp, float *w, float *z, int *ldz, float *work, int *info);
void sspgvd(int *itype, char *jobz, char *uplo, int *n, float *ap, float *bp, float *w, float *z, int *ldz, float *work, int *lwork, int *iwork, int *liwork, int *info);
void sspgvx(int *itype, char *jobz, char *range, char *uplo, int *n, float *ap, float *bp, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z, int *ldz, float *work, int *iwork, int *ifail, int *info);
void ssprfs(char *uplo, int *n, int *nrhs, float *ap, float *afp, int *ipiv, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
void sspsv(char *uplo, int *n, int *nrhs, float *ap, int *ipiv, float *b, int *ldb, int *info);
void sspsvx(char *fact, char *uplo, int *n, int *nrhs, float *ap, float *afp, int *ipiv, float *b, int *ldb, float *x,
             int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);
void sstegr(char * jobz, char * range, int * n, float * d, float * e, float * vl, float * vu, int * il, int * iu, float * abstol, int * m, float * w, float * z, int * ldz, int * isuppz, float * work, int * lwork, int * iwork, int * liwork, int * info);
void sstevd();
void sstevr(char * jobz, char * range, int * n, float * d, float * e, float * vl, float * vu, int * il, int * iu, float * abstol, int * m, float * w, float * z, int * ldz, int * isuppz, float * work, int * lwork, int * iwork, int * liwork, int * info);
void sstevx();
void ssycon(char * uplo, int * n, float * a, int * lda, int * ipiv, float * anorm, float * rcond, float * work, int * iwork, int * info);
void ssyevd(char *jobz, char *uplo, int *n, float *a, int *lda,
             float *w, float *work, int *lwork, int *iwork, int *liwork, int *info);
void ssyevr(char *jobz, char *range, char *uplo, int *n, float *a, int *lda,
             float *vl, float *vu, int *il, int *iu, float *abstol,
             int *m, float *w, float *z, int *ldz, int *isuppz, float *work, int *lwork,
             int *iwork, int *liwork, int *info);
void ssyevx(char *jobz, char *range, char *uplo, int *n, float *a, int *lda,
             float *vl, float *vu, int *il, int *iu, float *abstol,
             int *m, float *w, float *z, int *ldz, float *work, int *lwork,
             int *iwork, int *ifail, int *info);
void ssygst(int * itype, char * uplo, int * n, float * a, int * lda, const float * b, int * ldb, int * info);
void ssygv(int* itype, char* jobz, char* uplo, int* n, float* a, int* lda, float* b, int* ldb, float* w, float* work, int* lwork, int* info);
void ssygvd(int* itype, char* jobz, char* uplo, int* n, float* a, int* lda, float* b, int* ldb, float* w, float* work, int* lwork, int* iwork, int* liwork, int* info);
void ssygvx(int* itype, char* jobz, char* range, char* uplo, int* n, float* a, int* lda, float* b, int* ldb, float* vl, float* vu, int* il, int* iu, float* abstol, int* m, float* w, float* z, int* ldz, float* work, int* lwork, int* iwork, int* ifail, int* info);
void ssyrfs(char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
void ssysv(char *uplo, int *n, int *nrhs, float *a, int *lda,
            int *ipiv, float *b, int *ldb, float *work, int *lwork, int *info);
void ssysvx(char *fact, char *uplo, int *n, int *nrhs,
             float *a, int *lda, float *af, int *ldaf, int *ipiv,
             float *b, int *ldb, float *x, int *ldx,
             float *rcond, float *ferr, float *berr,
             float *work, int *lwork, int *iwork, int *info);
void stbcon(char *norm, char *uplo, char *diag, int *n, int *kd, float *ab, int *ldab, float *rcond, float *work, int *iwork, int *info);
void stbrfs(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
void stbsv(const char *uplo, const char *trans, const char *diag,
            const int *n, const int *k, const float *a, const int *lda,
            float *x, const int *incx);
void stbtrs(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *b, int *ldb, int *info);
void stgevc(char * side, char * howmny, int * select, int * n, const float * s, int * lds, const float * p, int * ldp, float * vl, int * ldvl, float * vr, int * ldvr, int * mm, int * m, float * work, int * info);
void stgexc(int * wantq, int * wantz, int * n, float * a, int * lda, float * b, int * ldb, float * q, int * ldq, float * z, int * ldz, int * ifst, int * ilst, float * work, int * lwork, int * info);
void stgsen(int * ijob, int * wantq, int * wantz, int * select, int * n, float * a, int * lda, float * b, int * ldb, float * alphar, float * alphai, float * beta, float * q, int * ldq, float * z, int * ldz, int * m, float * pl, float * pr, float * dif, float * work, int * lwork, int * iwork, int * liwork, int * info);
void stgsja(char * jobu, char * jobv, char * jobq, int * m, int * p, int * n, int * k, int * l, float * a, int * lda, float * b, int * ldb, float * tola, float * tolb, float * alpha, float * beta, float * u, int * ldu, float * v, int * ldv, float * q, int * ldq, float * work, int * ncycle, int * info);
void stgsna(char * job, char * howmny, int * select, int * n, const float * a, int * lda, const float * b, int * ldb, const float * vl, int * ldvl, const float * vr, int * ldvr, float * s, float * dif, int * mm, int * m, float * work, int * lwork, int * iwork, int * info);
void stgsy2(char * trans, int * ijob, int * m, int * n, const float * a, int * lda, const float * b, int * ldb, float * c, int * ldc, const float * d, int * ldd, const float * e, int * lde, float * f, int * ldf, float * scale, float * rdsum, float * rdscal, int * iwork, int * pq, int * info);
void stgsyl(char * trans, int * ijob, int * m, int * n, const float * a, int * lda, const float * b, int * ldb, float * c, int * ldc, const float * d, int * ldd, const float * e, int * lde, float * f, int * ldf, float * scale, float * dif, float * work, int * lwork, int * iwork, int * info);
void stpcon(char *norm, char *uplo, char *diag, int *n, float *ap, float *rcond, float *work, int *iwork, int *info);
void stptri(const char *uplo, const char *diag, const int *n, float *ap, int *info);
void stptrs(char *uplo, char *trans, char *diag, int *n, int *nrhs, float *ap, float *b, int *ldb, int *info);
void strcon(char *norm, char *uplo, char *diag, int *n, float *a, int *lda, float *rcond, float *work, int *iwork, int *info);
void strevc(char * side, char * howmny, int * select, int * n, const float * t, int * ldt, float * vl, int * ldvl, float * vr, int * ldvr, int * mm, int * m, float * work, int * info);
void strrfs(char *uplo, char *trans, char *diag, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
void strsm(char *side, char *uplo, char *transa, char *diag,
            int *m, int *n,
            float *alpha, const float *a, int *lda,
            float *b, int *ldb);
void stzrzf(int * m, int * n, float * a, int * lda, float * tau, float * work, int * lwork, int * info);
void zbdsqr(char * uplo, int * n, int * ncvt, int * nru, int * ncc, double * d, double * e, double _Complex * vt, int * ldvt, double _Complex * u, int * ldu, double _Complex * c, int * ldc, double * rwork, int * info);
void zgbcon(const char *norm, const int *n, const int *kl,
        const int *ku, const double _Complex *ab, const int *ldab, const int *ipiv,
        const double *anorm, double *rcond, double _Complex *work, int *iwork, int *info);
void zgbequ(int *m, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);
void zgbrfs(char *trans, int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *ldab, double _Complex *afb, int *ldafb, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zgbsv(int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *ldab, int *ipiv, double _Complex *b,
            int *ldb, int *info);
void zgbsvx(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs,
             double _Complex *ab, int *ldab, double _Complex *afb, int *ldafb, int *ipiv,
             char *equed, double *r_vec, double *c_vec, double _Complex *b, int *ldb,
             double _Complex *x, int *ldx, double *rcond, double *ferr, double *berr,
             double _Complex *work, double *rwork, int *iwork, int *info);
void zgbtrs(const char *trans, const int *n, const int *kl, const int *ku, const int *nrhs, const double _Complex *AB, const int *ldab, const int *ipiv, double _Complex *B, const int *ldb, int *info);
void zgebak(char *job, char *side, int *n, int *ilo, int *ihi, double *scale, int *m, double _Complex *v, int *ldv, int *info);
void zgebal(char *job, int *n, double _Complex *a, int *lda, int *ilo, int *ihi, double *scale, int *info);
void zgebd2(int * m, int * n, double _Complex * a, int * lda, double * d, double * e, double _Complex * tauq, double _Complex * taup, double _Complex * work, int * info);
void zgecon(char *norm, int *n, double _Complex *a, int *lda, double *anorm, double *rcond, double _Complex *work, double *rwork, int *info);
void zgeequ(int *m, int *n, double _Complex *a, int *lda, double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);
void zgeesx(char* jobvs, char* sort, void* select, char* sense, int* n, double _Complex* a, int* lda, int* sdim, double _Complex* w, double _Complex* vs, int* ldvs, double* rconde, double* rcondv, double _Complex* work, int* lwork, double* rwork, int* bwork, int* info);
void zgeevx(char *balanc, char *jobvl, char *jobvr, char *sense,
             int *n, double _Complex *a, int *lda, double _Complex *w,
             double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
             int *ilo, int *ihi, double *scale, double *abnrm, double *rconde,
             double *rcondv, double _Complex *work, int *lwork, double *rwork, int *info);
void zgehd2(int * n, int * ilo, int * ihi, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * info);
void zgehrd(int * n, int * ilo, int * ihi, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zgelq2(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * info);
void zgelqf(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zgels(char* trans, int* m, int* n, int* nrhs, double _Complex* a, int* lda, double _Complex* b, int* ldb, double _Complex* work, int* lwork, int* info);
void zgelsd(int* m, int* n, int* nrhs, double _Complex* a, int* lda, double _Complex* b, int* ldb, double* s, double* rcond, int* rank, double _Complex* work, int* lwork, double* rwork, int* iwork, int* info);
void zgelss(int* m, int* n, int* nrhs, double _Complex* a, int* lda, double _Complex* b, int* ldb, double* s, double* rcond, int* rank, double _Complex* work, int* lwork, double* rwork, int* info);
void zgeql2(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * info);
void zgeqlf(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zgeqp3(int * m, int * n, double _Complex * a, int * lda, int * jpvt, double _Complex * tau, double _Complex * work, int * lwork, double * rwork, int * info);
void zgeqpf(int * m, int * n, double _Complex * a, int * lda, int * jpvt, double _Complex * tau, double _Complex * work, double * rwork, int * info);
void zgerfs(char *trans, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zgerq2(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * info);
void zgerqf(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zgesvx(char* fact, char* trans, int* n, int* nrhs, double _Complex* a, int* lda, double _Complex* af, int* ldaf, int* ipiv, char* equed, double* r, double* c, double _Complex* b, int* ldb, double _Complex* x, int* ldx, double* rcond, double* ferr, double* berr, double _Complex* work, double* rwork, int* info);
void zgges(char* jobvsl, char* jobvsr, char* sort, void* selctg, int* n, double _Complex* a, int* lda, double _Complex* b, int* ldb, int* sdim, double _Complex* alpha, double _Complex* beta, double _Complex* vsl, int* ldvsl, double _Complex* vsr, int* ldvsr, double _Complex* work, int* lwork, double* rwork, int* bwork, int* info);
void zggesx(char* jobvsl, char* jobvsr, char* sort, void* selctg, char* sense, int* n, double _Complex* a, int* lda, double _Complex* b, int* ldb, int* sdim, double _Complex* alpha, double _Complex* beta, double _Complex* vsl, int* ldvsl, double _Complex* vsr, int* ldvsr, double* rconde, double* rcondv, double _Complex* work, int* lwork, double* rwork, int* iwork, int* liwork, int* bwork, int* info);
void zggev(char* jobvl, char* jobvr, int* n, double _Complex* a, int* lda, double _Complex* b, int* ldb, double _Complex* alpha, double _Complex* beta, double _Complex* vl, int* ldvl, double _Complex* vr, int* ldvr, double _Complex* work, int* lwork, double* rwork, int* info);
void zggevx(char* balanc, char* jobvl, char* jobvr, char* sense, int* n, double _Complex* a, int* lda, double _Complex* b, int* ldb, double _Complex* alpha, double _Complex* beta, double _Complex* vl, int* ldvl, double _Complex* vr, int* ldvr, int* ilo, int* ihi, double* lscale, double* rscale, double* abnrm, double* bbnrm, double* rconde, double* rcondv, double _Complex* work, int* lwork, double* rwork, int* iwork, int* bwork, int* info);
void zggglm(int* n, int* m, int* p, double _Complex* a, int* lda, double _Complex* b, int* ldb, double _Complex* d, double _Complex* x, double _Complex* y, double _Complex* work, int* lwork, int* info);
void zgghrd(char * compq, char * compz, int * n, int * ilo, int * ihi, double _Complex * a, int * lda, double _Complex * b, int * ldb, double _Complex * q, int * ldq, double _Complex * z, int * ldz, int * info);
void zgglse(int* m, int* n, int* p, double _Complex* a, int* lda, double _Complex* b, int* ldb, double _Complex* c, double _Complex* d, double _Complex* x, double _Complex* work, int* lwork, int* info);
void zgtcon(const char *norm, const int *n, const double _Complex *dl,
        const double _Complex *d, const double _Complex *du, const double _Complex *du2, const int *ipiv,
        const double *anorm, double *rcond, double _Complex *work, int *info);
void zgtrfs_(char *trans, int *n, int *nrhs, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *dlf, double _Complex *df, double _Complex *duf, double _Complex *du2, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info); void zgtrfs(char *trans, int *n, int *nrhs, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *dlf, double _Complex *df, double _Complex *duf, double _Complex *du2, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zgtsv(int *n, int *nrhs, double _Complex *dl, double _Complex *d, double _Complex *du,
            double _Complex *b, int *ldb, int *info);
void zgtsvx(char *fact, char *trans, int *n, int *nrhs, double _Complex *dl,
             double _Complex *d, double _Complex *du, double _Complex *dlf, double _Complex *df,
             double _Complex *duf, double _Complex *du2, int *ipiv, double _Complex *b, int *ldb,
             double _Complex *x, int *ldx, double *rcond, double *ferr, double *berr,
             double _Complex *work, double *rwork, int *iwork, int *info);
void zgttrf(int *n, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *du2, int *ipiv, int *info);
void zgttrs(const char *trans, const int *n, const int *nrhs, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *du2, const int *ipiv, double _Complex *B, const int *ldb, int *info);
void zhbev(char *jobz, char *uplo, int *n, int *kd, double _Complex *ab, int *ldab,
            double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork, int *info);
void zhbevd(char *jobz, char *uplo, int *n, int *kd, double _Complex *ab, int *ldab,
             double *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork,
             double *rwork, int *lrwork, int *iwork, int *liwork, int *info);
void zhbevx(char *jobz, char *range, char *uplo, int *n, int *kd, double _Complex *ab, int *ldab,
             double _Complex *q, int *ldq, double *vl, double *vu, int *il, int *iu, double *abstol,
             int *m, double *w, double _Complex *z, int *ldz, double _Complex *work,
             double *rwork, int *iwork, int *ifail, int *info);
void zhbgv(char *jobz, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab, double _Complex *bb,
            int *ldbb, double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork, int *info);
void zhbgvd(char *jobz, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab, double _Complex *bb,
             int *ldbb, double *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork,
             int *lrwork, int *iwork, int *liwork, int *info);
void zhbgvx(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab,
             double _Complex *bb, int *ldbb, double _Complex *q, int *ldq, double *vl, double *vu, int *il, int *iu,
             double *abstol, int *m, double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork,
             int *iwork, int *ifail, int *info);
void zhbtrf(char * uplo, int * n, int * kd, double _Complex * ab, int * ldab, int * info);
void zhecon(char * uplo, int * n, double _Complex * a, int * lda, int * ipiv, double * anorm, double * rcond, double _Complex * work, int * info);
void zheevr(char *jobz, char *range, char *uplo, int *n, double _Complex *a, int *lda,
             double *vl, double *vu, int *il, int *iu, double *abstol,
             int *m, double *w, double _Complex *z, int *ldz, int *isuppz,
             double _Complex *work, int *lwork, double *rwork, int *lrwork,
             int *iwork, int *liwork, int *info);
void zhegst(int * itype, char * uplo, int * n, double _Complex * a, int * lda, const double _Complex * b, int * ldb, int * info);
void zherfs(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zhesv(char *uplo, int *n, int *nrhs, _Complex double *a, int *lda,
            int *ipiv, _Complex double *b, int *ldb, _Complex double *work, int *lwork, int *info);
void zhetrf(char * uplo, int * n, double _Complex * a, int * lda, int * ipiv, double _Complex * work, int * lwork, int * info);
void zhetri(char * uplo, int * n, double _Complex * a, int * lda, const int * ipiv, double _Complex * work, int * info);
void zhetrs(char * uplo, int * n, int * nrhs, double _Complex * a, int * lda, int * ipiv, double _Complex * b, int * ldb, int * info);
void zhpcon(char *uplo, int *n, double _Complex *ap, int *ipiv, double *anorm, double *rcond, double _Complex *work, double *rwork, int *info);
void zhprfs(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zhpev(int *n, double _Complex *a, int *lda, int *info);
void zhpevd(int *n, double _Complex *a, int *lda, int *info);
void zhpevx(int *n, double _Complex *a, int *lda, int *info);
void zhpgv(int *n, double _Complex *a, int *lda, int *info);
void zhpgvd(int *n, double _Complex *a, int *lda, int *info);
void zhpgvx(int *n, double _Complex *a, int *lda, int *info);
void zhpr2(const char *uplo, const int *n, const double _Complex *alpha, const double _Complex *x, const int *incx,
            const double _Complex *y, const int *incy, double _Complex *ap);
void zhpsv(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb, int *info);
void zhptrf(char *uplo, int *n, double _Complex *ap, int *ipiv, int *info);
void zhptri(char *uplo, int *n, double _Complex *ap, int *ipiv, double _Complex *work, int *info);
void zhptrs(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb, int *info);
void zlabrd(int * m, int * n, int * nb, double _Complex * a, int * lda, double * d, double * e, double _Complex * tauq, double _Complex * taup, double _Complex * x, int * ldx, double _Complex * y, int * ldy);
void zlacrt(int *n, double _Complex *x, int *incx, double _Complex *y, int *incy);
void zpbcon(const char *uplo, const int *n, const int *kd,
        const double _Complex *ab, const int *ldab, const double *anorm, double *rcond,
        double _Complex *work, int *iwork, int *info);
void zpbequ(const char *uplo, const int *n, const int *kd,
        const double _Complex *ab, const int *ldab, double *s, double *scond, double *amax, int *info);
void zpbrfs_(char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *afb, int *ldafb, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info); void zpbrfs(char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *afb, int *ldafb, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zpbsv(char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *b, int *ldb,
            int *info);
void zpbsvx(char* fact, char* uplo, int* n, int* kd, int* nrhs, double _Complex* ab, int* ldab, double _Complex* afb, int* ldafb, char* equed, double* s, double _Complex* b, int* ldb, double _Complex* x, int* ldx, double* rcond, double* ferr, double* berr, double _Complex* work, double* rwork, int* info);
void zpbtrf(const char *uplo, const int *n, const int *kd, double _Complex *ab, const int *ldab, int *info);
void zpbtrs(const char *uplo, const int *n, const int *kd, const int *nrhs, const double _Complex *ab, const int *ldab,
             double _Complex *b, const int *ldb, int *info);
void zpocon(char * uplo, int * n, double _Complex * a, int * lda, double * anorm, double * rcond, double _Complex * work, double * rwork, int * info);
void zpoequ(const int *n, const double _Complex *a, const int *lda,
        double *s, double *scond, double *amax, int *info);
void zporfs(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zposv(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb, int *info);
void zposvx(char* fact, char* uplo, int* n, int* nrhs, double _Complex* a, int* lda, double _Complex* af, int* ldaf, char* equed, double* s, double _Complex* b, int* ldb, double _Complex* x, int* ldx, double* rcond, double* ferr, double* berr, double _Complex* work, double* rwork, int* info);
void zppcon(char *uplo, int *n, double _Complex *ap, double *anorm, double *rcond, double _Complex *work, double *rwork, int *info);
void zppequ(const char *uplo, const int *n, const double _Complex *ap,
        double *s, double *scond, double *amax, int *info);
void zpprfs(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zppsv(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *b, int *ldb, int *info);
void zppsvx(char* fact, char* uplo, int* n, int* nrhs, double _Complex* ap, double _Complex* afp, char* equed, double* s, double _Complex* b, int* ldb, double _Complex* x, int* ldx, double* rcond, double* ferr, double* berr, double _Complex* work, double* rwork, int* info);
void zpptrf(const char *uplo, const int *n, double _Complex *ap, int *info);
void zpptri(const char *uplo, const int *n, double _Complex *ap, int *info);
void zpptrs(const char *uplo, const int *n, const int *nrhs, const double _Complex *ap, double _Complex *b,
             const int *ldb, int *info);
void zptcon(const int *n, const double *d, const double _Complex *e,
        const double *anorm, double *rcond, double *work, int *info);
void zptrfs_(char *uplo, int *n, int *nrhs, double *d, double _Complex *e, double *df, double _Complex *ef, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info); void zptrfs(char *uplo, int *n, int *nrhs, double *d, double _Complex *e, double *df, double _Complex *ef, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zptsv(int *n, int *nrhs, double *d, double _Complex *e, double _Complex *b, int *ldb, int *info);
void zptsvx(char *fact, int *n, int *nrhs, double *d, double _Complex *e,
             double *df, double _Complex *ef, double _Complex *b, int *ldb,
             double _Complex *x, int *ldx, double *rcond, double *ferr,
             double *berr, double _Complex *work, int *info);
void zpttrf(int *n, double *d, double _Complex *e, int *info);
void zpttrs(const char *uplo, const int *n, const int *nrhs, const double *d, const double _Complex *e, double _Complex *B, const int *ldb, int *info);
void zrot(const int *n_ptr, double _Complex *zx, const int *incx_ptr, double _Complex *zy, const int *incy_ptr, const double *c_ptr, const double _Complex *s_ptr);
void zspcon(char *uplo, int *n, double _Complex *ap, int *ipiv, double *anorm, double *rcond, double _Complex *work, int *info);
void zspsv(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb, int *info);
void zsptrf(char *uplo, int *n, double _Complex *ap, int *ipiv, int *info);
void zsptri(char *uplo, int *n, double _Complex *ap, int *ipiv, double _Complex *work, int *info);
void zsptrs(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb, int *info);
void zstedc(char * compz, int * n, double * d, double * e, double _Complex * z, int * ldz, double _Complex * work, int * lwork, double * rwork, int * lrwork, int * iwork, int * liwork, int * info);
void zstegr(char * jobz, char * range, int * n, double * d, double * e, double * vl, double * vu, int * il, int * iu, double * abstol, int * m, double * w, double _Complex * z, int * ldz, int * isuppz, double * work, int * lwork, int * iwork, int * liwork, int * info);
void zstein(int * n, const double * d, const double * e, int * m, const double * w, const int * iblock, const int * isplit, double _Complex * z, int * ldz, double * work, int * iwork, int * ifail, int * info);
void zsycon(char * uplo, int * n, double _Complex * a, int * lda, int * ipiv, double * anorm, double * rcond, double _Complex * work, int * info);
void zsygst(int * itype, char * uplo, int * n, double _Complex * a, int * lda, const double _Complex * b, int * ldb, int * info);
void zsyrfs(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zsysv(char* uplo, int* n, int* nrhs, double _Complex* a, int* lda, int* ipiv, double _Complex* b, int* ldb, double _Complex* work, int* lwork, int* info);
void zsytrd(char * uplo, int * n, double _Complex * a, int * lda, double _Complex * d, double _Complex * e, double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zsytrf(char * uplo, int * n, double _Complex * a, int * lda, int * ipiv, double _Complex * work, int * lwork, int * info);
void zsytri(char * uplo, int * n, double _Complex * a, int * lda, const int * ipiv, double _Complex * work, int * info);
void zsytrs(char * uplo, int * n, int * nrhs, double _Complex * a, int * lda, int * ipiv, double _Complex * b, int * ldb, int * info);
void ztbcon(char * norm, char * uplo, char * diag, int * n, int * kd, double _Complex * ab, int * ldab, double * rcond, double _Complex * work, double * rwork, int * info);
void ztbrfs(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void ztbtrs(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *b, int *ldb, int *info);
void ztgevc(char * side, char * howmny, int * select, int * n, const double _Complex * s, int * lds, const double _Complex * p, int * ldp, double _Complex * vl, int * ldvl, double _Complex * vr, int * ldvr, int * mm, int * m, double _Complex * work, double * rwork, int * info);
void ztgexc(int * wantq, int * wantz, int * n, double _Complex * a, int * lda, double _Complex * b, int * ldb, double _Complex * q, int * ldq, double _Complex * z, int * ldz, int * ifst, int * ilst, int * info);
void ztgsen(int * ijob, int * wantq, int * wantz, int * select, int * n, double _Complex * a, int * lda, double _Complex * b, int * ldb, double _Complex * alpha, double _Complex * beta, double _Complex * q, int * ldq, double _Complex * z, int * ldz, int * m, double * pl, double * pr, double * dif, double _Complex * work, int * lwork, int * iwork, int * liwork, int * info);
void ztgsja(char * jobu, char * jobv, char * jobq, int * m, int * p, int * n, int * k, int * l, double _Complex * a, int * lda, double _Complex * b, int * ldb, double * tola, double * tolb, double * alpha, double * beta, double _Complex * u, int * ldu, double _Complex * v, int * ldv, double _Complex * q, int * ldq, double _Complex * work, int * ncycle, int * info);
void ztgsna(char * job, char * howmny, int * select, int * n, const double _Complex * a, int * lda, const double _Complex * b, int * ldb, const double _Complex * vl, int * ldvl, const double _Complex * vr, int * ldvr, double * s, double * dif, int * mm, int * m, double _Complex * work, int * lwork, int * iwork, int * info);
void ztgsy2(char * trans, int * ijob, int * m, int * n, const double _Complex * a, int * lda, const double _Complex * b, int * ldb, double _Complex * c, int * ldc, const double _Complex * d, int * ldd, const double _Complex * e, int * lde, double _Complex * f, int * ldf, double * scale, double * rdsum, double * rdscal, int * info);
void ztgsyl(char * trans, int * ijob, int * m, int * n, const double _Complex * a, int * lda, const double _Complex * b, int * ldb, double _Complex * c, int * ldc, const double _Complex * d, int * ldd, const double _Complex * e, int * lde, double _Complex * f, int * ldf, double * scale, double * dif, double _Complex * work, int * lwork, int * iwork, int * info);
void ztpcon(char * norm, char * uplo, char * diag, int * n, double _Complex * ap, double * rcond, double _Complex * work, double * rwork, int * info);
void ztptri(const char *uplo, const char *diag, const int *n, double _Complex *ap, int *info);
void ztptrs(char *uplo, char *trans, char *diag, int *n, int *nrhs, double _Complex *ap, double _Complex *b, int *ldb, int *info);
void ztrcon(char *norm, char *uplo, char *diag, int *n, double _Complex *a, int *lda, double *rcond, double _Complex *work, int *info);
void ztrevc(char * side, char * howmny, int * select, int * n, const double _Complex * t, int * ldt, double _Complex * vl, int * ldvl, double _Complex * vr, int * ldvr, int * mm, int * m, double _Complex * work, double * rwork, int * info);
void ztrrfs(char *uplo, char *trans, char *diag, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void ztzrzf(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zung2l(int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * info);
void zungbr(char * vect, int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zunghr(int * n, int * ilo, int * ihi, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zungl2(int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * info);
void zunglq(int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zungql(int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zungqr(int *m, int *n, int *k,
             double _Complex *a, int *lda, const double _Complex *tau,
             double _Complex *work, int *lwork, int *info);
void zungr2(int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * info);
void zungrq(int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zungtr(char * uplo, int * n, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zunmlq(char * side, char * trans, int * m, int * n, int * k, const double _Complex * a, int * lda, const double _Complex * tau, double _Complex * c, int * ldc, double _Complex * work, int * lwork, int * info);
void zunmql(char * side, char * trans, int * m, int * n, int * k, const double _Complex * a, int * lda, const double _Complex * tau, double _Complex * c, int * ldc, double _Complex * work, int * lwork, int * info);
void zunmr3(char * side, char * trans, int * m, int * n, int * k, int * l, const double _Complex * a, int * lda, const double _Complex * tau, double _Complex * c, int * ldc, double _Complex * work, int * info);
void zunmrq(char * side, char * trans, int * m, int * n, int * k, const double _Complex * a, int * lda, const double _Complex * tau, double _Complex * c, int * ldc, double _Complex * work, int * lwork, int * info);
void zunmrz(char * side, char * trans, int * m, int * n, int * k, int * l, const double _Complex * a, int * lda, const double _Complex * tau, double _Complex * c, int * ldc, double _Complex * work, int * lwork, int * info);
/* === End auto-generated === */


/* === Auto-generated no-underscore LAPACK C aliases === */
void cbdsqr(char * uplo, int * n, int * ncvt, int * nru, int * ncc, float * d, float * e, float _Complex * vt, int * ldvt, float _Complex * u, int * ldu, float _Complex * c, int * ldc, float * rwork, int * info);
void cgbcon(const char *norm, const int *n, const int *kl,
        const int *ku, const float _Complex *ab, const int *ldab, const int *ipiv,
        const float *anorm, float *rcond, float _Complex *work, int *iwork, int *info);
void cgbequ(int *m, int *n, int *kl, int *ku, float _Complex *ab, int *ldab, float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);
void cgbmvx();
void cgbrfs(char *trans, int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void cgbsv(int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *ldab, int *ipiv, float _Complex *b, int *ldb,
            int *info);
void cgbsvx(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs,
             float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb, int *ipiv,
             char *equed, float *r_vec, float *c_vec, float _Complex *b, int *ldb,
             float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr,
             float _Complex *work, float *rwork, int *iwork, int *info);
void cgbtrf(const int *m, const int *n, const int *kl, const int *ku, float _Complex *ab, const int *ldab, int *ipiv,
             int *info);
void cgbtrs(const char *trans, const int *n, const int *kl, const int *ku, const int *nrhs, const float _Complex *AB, const int *ldab, const int *ipiv, float _Complex *B, const int *ldb, int *info);
void cgebak(char *job, char *side, int *n, int *ilo, int *ihi, float *scale, int *m, float _Complex *v, int *ldv, int *info);
void cgebal(char *job, int *n, float _Complex *a, int *lda, int *ilo, int *ihi, float *scale, int *info);
void cgebd2(int * m, int * n, float _Complex * a, int * lda, float * d, float * e, float _Complex * tauq, float _Complex * taup, float _Complex * work, int * info);
void cgecon(char *norm, int *n, float _Complex *a, int *lda, float *anorm, float *rcond, float _Complex *work, float *rwork, int *info);
void cgeequ(int *m, int *n, float _Complex *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);
void cgeesx(char* jobvs, char* sort, void* select, char* sense, int* n, float _Complex* a, int* lda, int* sdim, float _Complex* w, float _Complex* vs, int* ldvs, float* rconde, float* rcondv, float _Complex* work, int* lwork, float* rwork, int* bwork, int* info);
void cgeevx(char *balanc, char *jobvl, char *jobvr, char *sense,
             int *n, float _Complex *a, int *lda, float _Complex *w,
             float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
             int *ilo, int *ihi, float *scale, float *abnrm, float *rconde,
             float *rcondv, float _Complex *work, int *lwork, float *rwork, int *info);
void cgehd2(int * n, int * ilo, int * ihi, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * info);
void cgehrd(int * n, int * ilo, int * ihi, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cgelq2(int * m, int * n, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * info);
void cgelqf(int * m, int * n, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cgels(char* trans, int* m, int* n, int* nrhs, float _Complex* a, int* lda, float _Complex* b, int* ldb, float _Complex* work, int* lwork, int* info);
void cgelsd(int* m, int* n, int* nrhs, float _Complex* a, int* lda, float _Complex* b, int* ldb, float* s, float* rcond, int* rank, float _Complex* work, int* lwork, float* rwork, int* iwork, int* info);
void cgelss(int* m, int* n, int* nrhs, float _Complex* a, int* lda, float _Complex* b, int* ldb, float* s, float* rcond, int* rank, float _Complex* work, int* lwork, float* rwork, int* info);
void cgeql2(int * m, int * n, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * info);
void cgeqlf(int * m, int * n, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cgeqp3(int * m, int * n, float _Complex * a, int * lda, int * jpvt, float _Complex * tau, float _Complex * work, int * lwork, float * rwork, int * info);
void cgeqpf(int * m, int * n, float _Complex * a, int * lda, int * jpvt, float _Complex * tau, float _Complex * work, float * rwork, int * info);
void cgerfs(char *trans, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void cgerq2(int * m, int * n, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * info);
void cgerqf(int * m, int * n, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cgesvx(char* fact, char* trans, int* n, int* nrhs, float _Complex* a, int* lda, float _Complex* af, int* ldaf, int* ipiv, char* equed, float* r, float* c, float _Complex* b, int* ldb, float _Complex* x, int* ldx, float* rcond, float* ferr, float* berr, float _Complex* work, float* rwork, int* info);
void cgges(char* jobvsl, char* jobvsr, char* sort, void* selctg, int* n, float _Complex* a, int* lda, float _Complex* b, int* ldb, int* sdim, float _Complex* alpha, float _Complex* beta, float _Complex* vsl, int* ldvsl, float _Complex* vsr, int* ldvsr, float _Complex* work, int* lwork, float* rwork, int* bwork, int* info);
void cggesx(char* jobvsl, char* jobvsr, char* sort, void* selctg, char* sense, int* n, float _Complex* a, int* lda, float _Complex* b, int* ldb, int* sdim, float _Complex* alpha, float _Complex* beta, float _Complex* vsl, int* ldvsl, float _Complex* vsr, int* ldvsr, float* rconde, float* rcondv, float _Complex* work, int* lwork, float* rwork, int* iwork, int* liwork, int* bwork, int* info);
void cggev(char* jobvl, char* jobvr, int* n, float _Complex* a, int* lda, float _Complex* b, int* ldb, float _Complex* alpha, float _Complex* beta, float _Complex* vl, int* ldvl, float _Complex* vr, int* ldvr, float _Complex* work, int* lwork, float* rwork, int* info);
void cggevx(char* balanc, char* jobvl, char* jobvr, char* sense, int* n, float _Complex* a, int* lda, float _Complex* b, int* ldb, float _Complex* alpha, float _Complex* beta, float _Complex* vl, int* ldvl, float _Complex* vr, int* ldvr, int* ilo, int* ihi, float* lscale, float* rscale, float* abnrm, float* bbnrm, float* rconde, float* rcondv, float _Complex* work, int* lwork, float* rwork, int* iwork, int* bwork, int* info);
void cggglm(int* n, int* m, int* p, float _Complex* a, int* lda, float _Complex* b, int* ldb, float _Complex* d, float _Complex* x, float _Complex* y, float _Complex* work, int* lwork, int* info);
void cgghrd(char * compq, char * compz, int * n, int * ilo, int * ihi, float _Complex * a, int * lda, float _Complex * b, int * ldb, float _Complex * q, int * ldq, float _Complex * z, int * ldz, int * info);
void cgglse(int* m, int* n, int* p, float _Complex* a, int* lda, float _Complex* b, int* ldb, float _Complex* c, float _Complex* d, float _Complex* x, float _Complex* work, int* lwork, int* info);
void cgtcon(const char *norm, const int *n, const float _Complex *dl,
        const float _Complex *d, const float _Complex *du, const float _Complex *du2, const int *ipiv,
        const float *anorm, float *rcond, float _Complex *work, int *info);
void cgtrfs_(char *trans, int *n, int *nrhs, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *dlf, float _Complex *df, float _Complex *duf, float _Complex *du2, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info); void cgtrfs(char *trans, int *n, int *nrhs, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *dlf, float _Complex *df, float _Complex *duf, float _Complex *du2, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void cgtsv(int *n, int *nrhs, float _Complex *dl, float _Complex *d, float _Complex *du,
            float _Complex *b, int *ldb, int *info);
void cgtsvx(char *fact, char *trans, int *n, int *nrhs, float _Complex *dl,
             float _Complex *d, float _Complex *du, float _Complex *dlf, float _Complex *df,
             float _Complex *duf, float _Complex *du2, int *ipiv, float _Complex *b, int *ldb,
             float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr,
             float _Complex *work, float *rwork, int *iwork, int *info);
void cgttrf(int *n, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *du2, int *ipiv, int *info);
void cgttrs(const char *trans, const int *n, const int *nrhs, float _Complex *dl, float _Complex *d, float _Complex *du, float _Complex *du2, const int *ipiv, float _Complex *B, const int *ldb, int *info);
void chbev(char *jobz, char *uplo, int *n, int *kd, float _Complex *ab, int *ldab,
            float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork, int *info);
void chbevd(char *jobz, char *uplo, int *n, int *kd, float _Complex *ab, int *ldab,
             float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork,
             float *rwork, int *lrwork, int *iwork, int *liwork, int *info);
void chbevx(char *jobz, char *range, char *uplo, int *n, int *kd, float _Complex *ab, int *ldab,
             float _Complex *q, int *ldq, float *vl, float *vu, int *il, int *iu, float *abstol,
             int *m, float *w, float _Complex *z, int *ldz, float _Complex *work,
             float *rwork, int *iwork, int *ifail, int *info);
void chbgv(char *jobz, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab, float _Complex *bb,
            int *ldbb, float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork, int *info);
void chbgvd(char *jobz, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab, float _Complex *bb,
             int *ldbb, float *w, float _Complex *z, int *ldz, float _Complex *work, int *lwork, float *rwork,
             int *lrwork, int *iwork, int *liwork, int *info);
void chbgvx(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, float _Complex *ab, int *ldab,
             float _Complex *bb, int *ldbb, float _Complex *q, int *ldq, float *vl, float *vu, int *il, int *iu,
             float *abstol, int *m, float *w, float _Complex *z, int *ldz, float _Complex *work, float *rwork,
             int *iwork, int *ifail, int *info);
void chbtrf(char * uplo, int * n, int * kd, float _Complex * ab, int * ldab, int * info);
void checon(char * uplo, int * n, float _Complex * a, int * lda, int * ipiv, float * anorm, float * rcond, float _Complex * work, int * info);
void cheevr(char *jobz, char *range, char *uplo, int *n, float _Complex *a, int *lda,
             float *vl, float *vu, int *il, int *iu, float *abstol,
             int *m, float *w, float _Complex *z, int *ldz, int *isuppz,
             float _Complex *work, int *lwork, float *rwork, int *lrwork,
             int *iwork, int *liwork, int *info);
void chegst(int * itype, char * uplo, int * n, float _Complex * a, int * lda, const float _Complex * b, int * ldb, int * info);
void cherfs(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void chesv(char *uplo, int *n, int *nrhs, _Complex float *a, int *lda,
            int *ipiv, _Complex float *b, int *ldb, _Complex float *work, int *lwork, int *info);
void chetrf(char * uplo, int * n, float _Complex * a, int * lda, int * ipiv, float _Complex * work, int * lwork, int * info);
void chetri(char *uplo, int *n, float _Complex *a, int *lda, int *ipiv, float _Complex *work, int *info);
void chetrs(char * uplo, int * n, int * nrhs, float _Complex * a, int * lda, int * ipiv, float _Complex * b, int * ldb, int * info);
void chpcon(char *uplo, int *n, float _Complex *ap, int *ipiv, float *anorm, float *rcond, float _Complex *work, float *rwork, int *info);
void chpev(int *n, float _Complex *a, int *lda, int *info);
void chpevd(int *n, float _Complex *a, int *lda, int *info);
void chpevx(int *n, float _Complex *a, int *lda, int *info);
void chpgv(int *n, float _Complex *a, int *lda, int *info);
void chpgvd(int *n, float _Complex *a, int *lda, int *info);
void chpgvx(int *n, float _Complex *a, int *lda, int *info);
void chpr2(const char *uplo, const int *n, const float _Complex *alpha, const float _Complex *x, const int *incx,
            const float _Complex *y, const int *incy, float _Complex *ap);
void chprfs(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void chpsv(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb, int *info);
void chptrf(char *uplo, int *n, float _Complex *ap, int *ipiv, int *info);
void chptri(char *uplo, int *n, float _Complex *ap, int *ipiv, float _Complex *work, int *info);
void chptrs(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb, int *info);
void clabrd(int * m, int * n, int * nb, float _Complex * a, int * lda, float * d, float * e, float _Complex * tauq, float _Complex * taup, float _Complex * x, int * ldx, float _Complex * y, int * ldy);
void cpbcon(const char *uplo, const int *n, const int *kd,
        const float _Complex *ab, const int *ldab, const float *anorm, float *rcond,
        float _Complex *work, int *iwork, int *info);
void cpbequ(const char *uplo, const int *n, const int *kd,
        const float _Complex *ab, const int *ldab, float *s, float *scond, float *amax, int *info);
void cpbrfs_(char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info); void cpbrfs(char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void cpbsv(char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *b, int *ldb,
            int *info);
void cpbsvx(char* fact, char* uplo, int* n, int* kd, int* nrhs, float _Complex* ab, int* ldab, float _Complex* afb, int* ldafb, char* equed, float* s, float _Complex* b, int* ldb, float _Complex* x, int* ldx, float* rcond, float* ferr, float* berr, float _Complex* work, float* rwork, int* info);
void cpbtrf(const char *uplo, const int *n, const int *kd, float _Complex *ab, const int *ldab, int *info);
void cpbtrs(const char *uplo, const int *n, const int *kd, const int *nrhs, const float _Complex *ab, const int *ldab,
             float _Complex *b, const int *ldb, int *info);
void cpocon(char * uplo, int * n, float _Complex * a, int * lda, float * anorm, float * rcond, float _Complex * work, float * rwork, int * info);
void cpoequ(const int *n, const float _Complex *a, const int *lda,
        float *s, float *scond, float *amax, int *info);
void cporfs(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void cposv(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, int *info);
void cposvx(char* fact, char* uplo, int* n, int* nrhs, float _Complex* a, int* lda, float _Complex* af, int* ldaf, char* equed, float* s, float _Complex* b, int* ldb, float _Complex* x, int* ldx, float* rcond, float* ferr, float* berr, float _Complex* work, float* rwork, int* info);
void cppcon(char *uplo, int *n, float _Complex *ap, float *anorm, float *rcond, float _Complex *work, float *rwork, int *info);
void cppequ(const char *uplo, const int *n, const float _Complex *ap,
        float *s, float *scond, float *amax, int *info);
void cpprfs(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void cppsv(char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *b, int *ldb, int *info);
void cppsvx(char* fact, char* uplo, int* n, int* nrhs, float _Complex* ap, float _Complex* afp, char* equed, float* s, float _Complex* b, int* ldb, float _Complex* x, int* ldx, float* rcond, float* ferr, float* berr, float _Complex* work, float* rwork, int* info);
void cpptrf(const char *uplo, const int *n, float _Complex *ap, int *info);
void cpptri(const char *uplo, const int *n, float _Complex *ap, int *info);
void cpptrs(const char *uplo, const int *n, const int *nrhs, const float _Complex *ap, float _Complex *b,
             const int *ldb, int *info);
void cptcon(const int *n, const float *d, const float _Complex *e,
        const float *anorm, float *rcond, float *work, int *info);
void cptrfs_(char *uplo, int *n, int *nrhs, float *d, float _Complex *e, float *df, float _Complex *ef, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info); void cptrfs(char *uplo, int *n, int *nrhs, float *d, float _Complex *e, float *df, float _Complex *ef, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void cptsv(int *n, int *nrhs, float *d, float _Complex *e, float _Complex *b, int *ldb, int *info);
void cptsvx(char *fact, int *n, int *nrhs, float *d, float _Complex *e,
             float *df, float _Complex *ef, float _Complex *b, int *ldb,
             float _Complex *x, int *ldx, float *rcond, float *ferr,
             float *berr, float _Complex *work, int *info);
void cpttrf(int *n, float *d, float _Complex *e, int *info);
void cpttrs(const char *uplo, const int *n, const int *nrhs, const float *d, const float _Complex *e, float _Complex *B, const int *ldb, int *info);
void cspcon(char *uplo, int *n, float _Complex *ap, int *ipiv, float *anorm, float *rcond, float _Complex *work, int *info);
void cspsv(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb, int *info);
void csptrf(char *uplo, int *n, float _Complex *ap, int *ipiv, int *info);
void csptri(char *uplo, int *n, float _Complex *ap, int *ipiv, float _Complex *work, int *info);
void csptrs(char *uplo, int *n, int *nrhs, float _Complex *ap, int *ipiv, float _Complex *b, int *ldb, int *info);
void cstedc(char * compz, int * n, float * d, float * e, float _Complex * z, int * ldz, float _Complex * work, int * lwork, float * rwork, int * lrwork, int * iwork, int * liwork, int * info);
void cstegr(char * jobz, char * range, int * n, float * d, float * e, float * vl, float * vu, int * il, int * iu, float * abstol, int * m, float * w, float _Complex * z, int * ldz, int * isuppz, float * work, int * lwork, int * iwork, int * liwork, int * info);
void cstein(int * n, const float * d, const float * e, int * m, const float * w, const int * iblock, const int * isplit, float _Complex * z, int * ldz, float * work, int * iwork, int * ifail, int * info);
void csycon(char * uplo, int * n, float _Complex * a, int * lda, int * ipiv, float * anorm, float * rcond, float _Complex * work, int * info);
void csygst(int * itype, char * uplo, int * n, float _Complex * a, int * lda, const float _Complex * b, int * ldb, int * info);
void csyrfs(char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *af, int *ldaf, int *ipiv, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void csysv(char* uplo, int* n, int* nrhs, float _Complex* a, int* lda, int* ipiv, float _Complex* b, int* ldb, float _Complex* work, int* lwork, int* info);
void csytrd(char * uplo, int * n, float _Complex * a, int * lda, float _Complex * d, float _Complex * e, float _Complex * tau, float _Complex * work, int * lwork, int * info);
void csytrf(char * uplo, int * n, float _Complex * a, int * lda, int * ipiv, float _Complex * work, int * lwork, int * info);
void csytri(char * uplo, int * n, float _Complex * a, int * lda, const int * ipiv, float _Complex * work, int * info);
void csytri2(char * uplo, int * n, float _Complex * a, int * lda, const int * ipiv, float _Complex * work, int * lwork, int * info);
void csytrs(char * uplo, int * n, int * nrhs, float _Complex * a, int * lda, int * ipiv, float _Complex * b, int * ldb, int * info);
void ctbcon(char * norm, char * uplo, char * diag, int * n, int * kd, float _Complex * ab, int * ldab, float * rcond, float _Complex * work, float * rwork, int * info);
void ctbrfs(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void ctbtrs(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *b, int *ldb, int *info);
void ctgevc(char * side, char * howmny, int * select, int * n, const float _Complex * s, int * lds, const float _Complex * p, int * ldp, float _Complex * vl, int * ldvl, float _Complex * vr, int * ldvr, int * mm, int * m, float _Complex * work, float * rwork, int * info);
void ctgexc(int * wantq, int * wantz, int * n, float _Complex * a, int * lda, float _Complex * b, int * ldb, float _Complex * q, int * ldq, float _Complex * z, int * ldz, int * ifst, int * ilst, int * info);
void ctgsen(int * ijob, int * wantq, int * wantz, int * select, int * n, float _Complex * a, int * lda, float _Complex * b, int * ldb, float _Complex * alpha, float _Complex * beta, float _Complex * q, int * ldq, float _Complex * z, int * ldz, int * m, float * pl, float * pr, float * dif, float _Complex * work, int * lwork, int * iwork, int * liwork, int * info);
void ctgsja(char * jobu, char * jobv, char * jobq, int * m, int * p, int * n, int * k, int * l, float _Complex * a, int * lda, float _Complex * b, int * ldb, float * tola, float * tolb, float * alpha, float * beta, float _Complex * u, int * ldu, float _Complex * v, int * ldv, float _Complex * q, int * ldq, float _Complex * work, int * ncycle, int * info);
void ctgsna(char * job, char * howmny, int * select, int * n, const float _Complex * a, int * lda, const float _Complex * b, int * ldb, const float _Complex * vl, int * ldvl, const float _Complex * vr, int * ldvr, float * s, float * dif, int * mm, int * m, float _Complex * work, int * lwork, int * iwork, int * info);
void ctgsy2(char * trans, int * ijob, int * m, int * n, const float _Complex * a, int * lda, const float _Complex * b, int * ldb, float _Complex * c, int * ldc, const float _Complex * d, int * ldd, const float _Complex * e, int * lde, float _Complex * f, int * ldf, float * scale, float * rdsum, float * rdscal, int * info);
void ctgsyl(char * trans, int * ijob, int * m, int * n, const float _Complex * a, int * lda, const float _Complex * b, int * ldb, float _Complex * c, int * ldc, const float _Complex * d, int * ldd, const float _Complex * e, int * lde, float _Complex * f, int * ldf, float * scale, float * dif, float _Complex * work, int * lwork, int * iwork, int * info);
void ctpcon(char * norm, char * uplo, char * diag, int * n, float _Complex * ap, float * rcond, float _Complex * work, float * rwork, int * info);
void ctptri(const char *uplo, const char *diag, const int *n, float _Complex *ap, int *info);
void ctptrs(char *uplo, char *trans, char *diag, int *n, int *nrhs, float _Complex *ap, float _Complex *b, int *ldb, int *info);
void ctrcon(char *norm, char *uplo, char *diag, int *n, float _Complex *a, int *lda, float *rcond, float _Complex *work, int *info);
void ctrevc(char * side, char * howmny, int * select, int * n, const float _Complex * t, int * ldt, float _Complex * vl, int * ldvl, float _Complex * vr, int * ldvr, int * mm, int * m, float _Complex * work, float * rwork, int * info);
void ctrrfs(char *uplo, char *trans, char *diag, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
void ctzrzf(int * m, int * n, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cung2l(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * info);
void cungbr(char * vect, int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cunghr(int * n, int * ilo, int * ihi, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cungl2(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * info);
void cunglq(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cungql(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cungqr(int * m, int * n, int * k, float _Complex * a, int * lda, float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cungr2(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * info);
void cungrq(int * m, int * n, int * k, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cungtr(char * uplo, int * n, float _Complex * a, int * lda, const float _Complex * tau, float _Complex * work, int * lwork, int * info);
void cunmlq(char * side, char * trans, int * m, int * n, int * k, const float _Complex * a, int * lda, const float _Complex * tau, float _Complex * c, int * ldc, float _Complex * work, int * lwork, int * info);
void cunmql(char * side, char * trans, int * m, int * n, int * k, const float _Complex * a, int * lda, const float _Complex * tau, float _Complex * c, int * ldc, float _Complex * work, int * lwork, int * info);
void cunmqr(char * side, char * trans, int * m, int * n, int * k, float _Complex * a, int * lda, float _Complex * tau, float _Complex * c, int * ldc, float _Complex * work, int * lwork, int * info);
void cunmr3(char * side, char * trans, int * m, int * n, int * k, int * l, const float _Complex * a, int * lda, const float _Complex * tau, float _Complex * c, int * ldc, float _Complex * work, int * info);
void cunmrq(char * side, char * trans, int * m, int * n, int * k, const float _Complex * a, int * lda, const float _Complex * tau, float _Complex * c, int * ldc, float _Complex * work, int * lwork, int * info);
void cunmrz(char * side, char * trans, int * m, int * n, int * k, int * l, const float _Complex * a, int * lda, const float _Complex * tau, float _Complex * c, int * ldc, float _Complex * work, int * lwork, int * info);
void dbdsdc(char * uplo, char * compq, int * n, double * d, double * e, double * u, int * ldu, double * vt, int * ldvt, double * q, int * iq, double * work, int * iwork, int * info);
void dgbequ(int *m, int *n, int *kl, int *ku, double *ab, int *ldab, double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);
void dgebak(char *job, char *side, int *n, int *ilo, int *ihi, double *scale, int *m, double *v, int *ldv, int *info);
void dgebal(char *job, int *n, double *a, int *lda, int *ilo, int *ihi, double *scale, int *info);
void dgebd2(int * m, int * n, double * a, int * lda, double * d, double * e, double * tauq, double * taup, double * work, int * info);
void dgebrd(int *m, int *n, double *a, int *lda, double *d, double *e,
             double *tauq, double *taup, double *work, int *lwork, int *info);
void dgeesx();
void dgeevx();
void dgehd2(int * n, int * ilo, int * ihi, double * a, int * lda, double * tau, double * work, int * info);
void dgelq2(int *m, int *n, double *A, int *lda, double *tau, double *work, int *info);
void dgelsd(int* m, int* n, int* nrhs, double* a, int* lda, double* b, int* ldb, double* s, double* rcond, int* rank, double* work, int* lwork, int* iwork, int* info);
void dgelss(int* m, int* n, int* nrhs, double* a, int* lda, double* b, int* ldb, double* s, double* rcond, int* rank, double* work, int* lwork, int* info);
void dgeql2(int *m, int *n, double *A, int *lda, double *tau, double *work, int *info);
void dgerq2(int *m, int *n, double *A, int *lda, double *tau, double *work, int *info);
void dgesdd(char* jobz, int* m, int* n, double* a, int* lda, double* s, double* u, int* ldu, double* vt, int* ldvt, double* work, int* lwork, int* iwork, int* info);
void dgges(char* jobvsl, char* jobvsr, char* sort, void* selctg, int* n, double* a, int* lda, double* b, int* ldb, int* sdim, double* alphar, double* alphai, double* beta, double* vsl, int* ldvsl, double* vsr, int* ldvsr, double* work, int* lwork, int* bwork, int* info);
void dggglm(int* n, int* m, int* p, double* a, int* lda, double* b, int* ldb, double* d, double* x, double* y, double* work, int* lwork, int* info);
void dgghrd(char * compq, char * compz, int * n, int * ilo, int * ihi, double * a, int * lda, double * b, int * ldb, double * q, int * ldq, double * z, int * ldz, int * info);
void dgglse(int* m, int* n, int* p, double* a, int* lda, double* b, int* ldb, double* c, double* d, double* x, double* work, int* lwork, int* info);
void dhbmv(const char *uplo, const int *n, const int *k, const double *alpha,
            const double *a, const int *lda, const double *x, const int *incx,
            const double *beta, double *y, const int *incy);
void dhseqr(char *job, char *compz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *w, double *z, int *ldz, double *work, int *lwork, int *info);
void dlabrd(int * m, int * n, int * nb, double * a, int * lda, double * d, double * e, double * tauq, double * taup, double * x, int * ldx, double * y, int * ldy);
void dlarrf();
void dlasq1();
void dlasq2();
void dlasq3();
void dorg2l(int * m, int * n, int * k, double * a, int * lda, const double * tau, double * work, int * info);
void dorgl2(int * m, int * n, int * k, double * a, int * lda, const double * tau, double * work, int * info);
void dorglq(int *m, int *n, int *k, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
void dorgr2(int * m, int * n, int * k, double * a, int * lda, const double * tau, double * work, int * info);
void dormr3(char * side, char * trans, int * m, int * n, int * k, int * l, const double * a, int * lda, const double * tau, double * c, int * ldc, double * work, int * info);
void dormrz(char * side, char * trans, int * m, int * n, int * k, int * l, const double * a, int * lda, const double * tau, double * c, int * ldc, double * work, int * lwork, int * info);
void dpbcon(const char *uplo, const int *n, const int *kd,
        const double *ab, const int *ldab, const double *anorm, double *rcond,
        double *work, int *iwork, int *info);
void dpbequ(const char *uplo, const int *n, const int *kd,
        const double *ab, const int *ldab, double *s, double *scond, double *amax, int *info);
void dpbrfs_(char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *afb, int *ldafb, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info); void dpbrfs(char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *afb, int *ldafb, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);
void dpbsv(char *uplo, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *b, int *ldb, int *info);
void dpbsvx(char* fact, char* uplo, int* n, int* kd, int* nrhs, double* ab, int* ldab, double* afb, int* ldafb, char* equed, double* s, double* b, int* ldb, double* x, int* ldx, double* rcond, double* ferr, double* berr, double* work, int* iwork, int* info);
void dpbtrf(const char *uplo, const int *n, const int *kd, double *ab, const int *ldab, int *info);
void dpbtrs(const char *uplo, const int *n, const int *kd, const int *nrhs, const double *ab, const int *ldab,
             double *b, const int *ldb, int *info);
void dposv(char *uplo, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, int *info);
void dpotri(char *uplo, int *n, double *a, int *lda, int *info);
void dppcon(const char *uplo, const int *n, const double *ap,
        const double *anorm, double *rcond, double *work, int *iwork, int *info);
void dppequ(const char *uplo, const int *n, const double *ap,
        double *s, double *scond, double *amax, int *info);
void dpprfs(char *uplo, int *n, int *nrhs, double *ap, double *afp, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);
void dppsv(char *uplo, int *n, int *nrhs, double *ap, double *b, int *ldb, int *info);
void dppsvx(char* fact, char* uplo, int* n, int* nrhs, double* ap, double* afp, char* equed, double* s, double* b, int* ldb, double* x, int* ldx, double* rcond, double* ferr, double* berr, double* work, int* iwork, int* info);
void dpptrf(const char *uplo, const int *n, double *ap, int *info);
void dpptri(const char *uplo, const int *n, double *ap, int *info);
void dpptrs(const char *uplo, const int *n, const int *nrhs, const double *ap, double *b, const int *ldb, int *info);
void dptcon(const int *n, const double *d, const double *e,
        const double *anorm, double *rcond, double *work, int *info);
void dptsv(int *n, int *nrhs, double *d, double *e, double *b, int *ldb, int *info);
void dptsvx(char *fact, int *n, int *nrhs, double *d, double *e,
             double *df, double *ef, double *b, int *ldb, double *x, int *ldx,
             double *rcond, double *ferr, double *berr, double *work, int *info);
void dsbev(char *jobz, char *uplo, int *n, int *kd, double *ab, int *ldab,
            double *w, double *z, int *ldz, double *work, int *info);
void dsbevd(char* jobz, char* uplo, int* n, int* kd, double* ab, int* ldab, double* w, double* z, int* ldz, double* work, int* lwork, int* iwork, int* liwork, int* info);
void dsbevx(char* jobz, char* range, char* uplo, int* n, int* kd, double* ab, int* ldab, double* q, int* ldq, double* vl, double* vu, int* il, int* iu, double* abstol, int* m, double* w, double* z, int* ldz, double* work, int* iwork, int* ifail, int* info);
void dsbgv(char *jobz, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb, int *ldbb, double *w,
            double *z, int *ldz, double *work, int *info);
void dsbgvd(char *jobz, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb, int *ldbb, double *w,
             double *z, int *ldz, double *work, int *lwork, int *iwork, int *liwork, int *info);
void dsbgvx(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, double *ab, int *ldab, double *bb,
             int *ldbb, double *q, int *ldq, double *vl, double *vu, int *il, int *iu, double *abstol, int *m,
             double *w, double *z, int *ldz, double *work, int *iwork, int *ifail, int *info);
void dsbtrf(char * uplo, int * n, int * kd, double * ab, int * ldab, int * info);
void dspcon(char * uplo, int * n, const double * ap, const int * ipiv, double * anorm, double * rcond, double * work, int * iwork, int * info);
void dspev(char *jobz, char *uplo, int *n, double *ap, double *w, double *z, int *ldz, double *work, int *info);
void dspevd(char *jobz, char *uplo, int *n, double *ap, double *w, double *z, int *ldz, double *work, int *lwork, int *iwork, int *liwork, int *info);
void dspevx(char *jobz, char *range, char *uplo, int *n, double *ap, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double *z, int *ldz, double *work, int *iwork, int *ifail, int *info);
void dspgv(int *itype, char *jobz, char *uplo, int *n, double *ap, double *bp, double *w, double *z, int *ldz, double *work, int *info);
void dspgvd(int *itype, char *jobz, char *uplo, int *n, double *ap, double *bp, double *w, double *z, int *ldz, double *work, int *lwork, int *iwork, int *liwork, int *info);
void dspgvx(int *itype, char *jobz, char *range, char *uplo, int *n, double *ap, double *bp, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, double *w, double *z, int *ldz, double *work, int *iwork, int *ifail, int *info);
void dspsv(char *uplo, int *n, int *nrhs, double *ap, int *ipiv, double *b, int *ldb, int *info);
void dspsvx(char *fact, char *uplo, int *n, int *nrhs, double *ap, double *afp, int *ipiv, double *b, int *ldb,
             double *x, int *ldx, double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info);
void dstegr(char * jobz, char * range, int * n, double * d, double * e, double * vl, double * vu, int * il, int * iu, double * abstol, int * m, double * w, double * z, int * ldz, int * isuppz, double * work, int * lwork, int * iwork, int * liwork, int * info);
void dstevd();
void dstevr(char * jobz, char * range, int * n, double * d, double * e, double * vl, double * vu, int * il, int * iu, double * abstol, int * m, double * w, double * z, int * ldz, int * isuppz, double * work, int * lwork, int * iwork, int * liwork, int * info);
void dstevx();
void dsycon(char * uplo, int * n, double * a, int * lda, int * ipiv, double * anorm, double * rcond, double * work, int * iwork, int * info);
void dsyevd(char *jobz, char *uplo, int *n, double *a, int *lda,
             double *w, double *work, int *lwork, int *iwork, int *liwork, int *info);
void dsyevr(char *jobz, char *range, char *uplo, int *n, double *a, int *lda,
             double *vl, double *vu, int *il, int *iu, double *abstol,
             int *m, double *w, double *z, int *ldz, int *isuppz, double *work, int *lwork,
             int *iwork, int *liwork, int *info);
void dsyevx(char *jobz, char *range, char *uplo, int *n, double *a, int *lda,
             double *vl, double *vu, int *il, int *iu, double *abstol,
             int *m, double *w, double *z, int *ldz, double *work, int *lwork,
             int *iwork, int *ifail, int *info);
void dsygst(int * itype, char * uplo, int * n, double * a, int * lda, const double * b, int * ldb, int * info);
void dsygv(int* itype, char* jobz, char* uplo, int* n, double* a, int* lda, double* b, int* ldb, double* w, double* work, int* lwork, int* info);
void dsygvd(int* itype, char* jobz, char* uplo, int* n, double* a, int* lda, double* b, int* ldb, double* w, double* work, int* lwork, int* iwork, int* liwork, int* info);
void dsygvx(int* itype, char* jobz, char* range, char* uplo, int* n, double* a, int* lda, double* b, int* ldb, double* vl, double* vu, int* il, int* iu, double* abstol, int* m, double* w, double* z, int* ldz, double* work, int* lwork, int* iwork, int* ifail, int* info);
void dsysv(char *uplo, int *n, int *nrhs, double *a, int *lda,
            int *ipiv, double *b, int *ldb, double *work, int *lwork, int *info);
void dsysvx(char *fact, char *uplo, int *n, int *nrhs,
             double *a, int *lda, double *af, int *ldaf, int *ipiv,
             double *b, int *ldb, double *x, int *ldx,
             double *rcond, double *ferr, double *berr,
             double *work, int *lwork, int *iwork, int *info);
void dtbcon(char *norm, char *uplo, char *diag, int *n, int *kd, double *ab, int *ldab, double *rcond, double *work, int *iwork, int *info);
void dtbrfs(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);
void dtbsv(const char *uplo, const char *trans, const char *diag,
            const int *n, const int *k, const double *a, const int *lda,
            double *x, const int *incx);
void dtbtrs(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, double *ab, int *ldab, double *b, int *ldb, int *info);
void dtgevc(char * side, char * howmny, int * select, int * n, const double * s, int * lds, const double * p, int * ldp, double * vl, int * ldvl, double * vr, int * ldvr, int * mm, int * m, double * work, int * info);
void dtgexc(int * wantq, int * wantz, int * n, double * a, int * lda, double * b, int * ldb, double * q, int * ldq, double * z, int * ldz, int * ifst, int * ilst, double * work, int * lwork, int * info);
void dtgsen(int * ijob, int * wantq, int * wantz, int * select, int * n, double * a, int * lda, double * b, int * ldb, double * alphar, double * alphai, double * beta, double * q, int * ldq, double * z, int * ldz, int * m, double * pl, double * pr, double * dif, double * work, int * lwork, int * iwork, int * liwork, int * info);
void dtgsja(char * jobu, char * jobv, char * jobq, int * m, int * p, int * n, int * k, int * l, double * a, int * lda, double * b, int * ldb, double * tola, double * tolb, double * alpha, double * beta, double * u, int * ldu, double * v, int * ldv, double * q, int * ldq, double * work, int * ncycle, int * info);
void dtgsna(char * job, char * howmny, int * select, int * n, const double * a, int * lda, const double * b, int * ldb, const double * vl, int * ldvl, const double * vr, int * ldvr, double * s, double * dif, int * mm, int * m, double * work, int * lwork, int * iwork, int * info);
void dtgsy2(char * trans, int * ijob, int * m, int * n, const double * a, int * lda, const double * b, int * ldb, double * c, int * ldc, const double * d, int * ldd, const double * e, int * lde, double * f, int * ldf, double * scale, double * rdsum, double * rdscal, int * iwork, int * pq, int * info);
void dtgsyl(char * trans, int * ijob, int * m, int * n, const double * a, int * lda, const double * b, int * ldb, double * c, int * ldc, const double * d, int * ldd, const double * e, int * lde, double * f, int * ldf, double * scale, double * dif, double * work, int * lwork, int * iwork, int * info);
void dtpcon(char *norm, char *uplo, char *diag, int *n, double *ap, double *rcond, double *work, int *iwork, int *info);
void dtptri(const char *uplo, const char *diag, const int *n, double *ap, int *info);
void dtptrs(char *uplo, char *trans, char *diag, int *n, int *nrhs, double *ap, double *b, int *ldb, int *info);
void dtrcon(char *norm, char *uplo, char *diag, int *n, double *a, int *lda, double *rcond, double *work, int *iwork, int *info);
void dtrevc(char * side, char * howmny, int * select, int * n, const double * t, int * ldt, double * vl, int * ldvl, double * vr, int * ldvr, int * mm, int * m, double * work, int * info);
void dtrrfs(char *uplo, char *trans, char *diag, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);
void dtrsm(char *side, char *uplo, char *transa, char *diag,
            int *m, int *n,
            double *alpha, const double *a, int *lda,
            double *b, int *ldb);
void dtzrzf(int * m, int * n, double * a, int * lda, double * tau, double * work, int * lwork, int * info);
void sbdsdc(char * uplo, char * compq, int * n, float * d, float * e, float * u, int * ldu, float * vt, int * ldvt, float * q, int * iq, float * work, int * iwork, int * info);
void sgbequ(int *m, int *n, int *kl, int *ku, float *ab, int *ldab, float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);
void sgebak(char *job, char *side, int *n, int *ilo, int *ihi, float *scale, int *m, float *v, int *ldv, int *info);
void sgebal(char *job, int *n, float *a, int *lda, int *ilo, int *ihi, float *scale, int *info);
void sgebd2(int * m, int * n, float * a, int * lda, float * d, float * e, float * tauq, float * taup, float * work, int * info);
void sgebrd(int *m, int *n, float *a, int *lda, float *d, float *e,
             float *tauq, float *taup, float *work, int *lwork, int *info);
void sgecon(char *norm, int *n, float *a, int *lda, float *anorm, float *rcond, float *work, int *iwork, int *info);
void sgeesx();
void sgeevx();
void sgehd2(int * n, int * ilo, int * ihi, float * a, int * lda, float * tau, float * work, int * info);
void sgelq2(int *m, int *n, float *A, int *lda, float *tau, float *work, int *info);
void sgelsd(int* m, int* n, int* nrhs, float* a, int* lda, float* b, int* ldb, float* s, float* rcond, int* rank, float* work, int* lwork, int* iwork, int* info);
void sgelss(int* m, int* n, int* nrhs, float* a, int* lda, float* b, int* ldb, float* s, float* rcond, int* rank, float* work, int* lwork, int* info);
void sgeql2(int *m, int *n, float *A, int *lda, float *tau, float *work, int *info);
void sgerq2(int *m, int *n, float *A, int *lda, float *tau, float *work, int *info);
void sgesdd(char* jobz, int* m, int* n, float* a, int* lda, float* s, float* u, int* ldu, float* vt, int* ldvt, float* work, int* lwork, int* iwork, int* info);
void sgges(char* jobvsl, char* jobvsr, char* sort, void* selctg, int* n, float* a, int* lda, float* b, int* ldb, int* sdim, float* alphar, float* alphai, float* beta, float* vsl, int* ldvsl, float* vsr, int* ldvsr, float* work, int* lwork, int* bwork, int* info);
void sggglm(int* n, int* m, int* p, float* a, int* lda, float* b, int* ldb, float* d, float* x, float* y, float* work, int* lwork, int* info);
void sgghrd(char * compq, char * compz, int * n, int * ilo, int * ihi, float * a, int * lda, float * b, int * ldb, float * q, int * ldq, float * z, int * ldz, int * info);
void sgglse(int* m, int* n, int* p, float* a, int* lda, float* b, int* ldb, float* c, float* d, float* x, float* work, int* lwork, int* info);
void shbmv(const char *uplo, const int *n, const int *k, const float *alpha,
            const float *a, const int *lda, const float *x, const int *incx,
            const float *beta, float *y, const int *incy);
void shseqr(char *job, char *compz, int *n, int *ilo, int *ihi, float *h, int *ldh, float *w, float *z, int *ldz, float *work, int *lwork, int *info);
void slabrd(int * m, int * n, int * nb, float * a, int * lda, float * d, float * e, float * tauq, float * taup, float * x, int * ldx, float * y, int * ldy);
void slarrf();
void slasq1();
void slasq2();
void slasq3();
void sorg2l(int * m, int * n, int * k, float * a, int * lda, const float * tau, float * work, int * info);
void sorgl2(int * m, int * n, int * k, float * a, int * lda, const float * tau, float * work, int * info);
void sorglq(int *m, int *n, int *k, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
void sorgr2(int * m, int * n, int * k, float * a, int * lda, const float * tau, float * work, int * info);
void sormr3(char * side, char * trans, int * m, int * n, int * k, int * l, const float * a, int * lda, const float * tau, float * c, int * ldc, float * work, int * info);
void sormrz(char * side, char * trans, int * m, int * n, int * k, int * l, const float * a, int * lda, const float * tau, float * c, int * ldc, float * work, int * lwork, int * info);
void spbcon(const char *uplo, const int *n, const int *kd,
        const float *ab, const int *ldab, const float *anorm, float *rcond,
        float *work, int *iwork, int *info);
void spbequ(const char *uplo, const int *n, const int *kd,
        const float *ab, const int *ldab, float *s, float *scond, float *amax, int *info);
void spbrfs_(char *uplo, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info); void spbrfs(char *uplo, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *afb, int *ldafb, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
void spbsv(char *uplo, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *b, int *ldb, int *info);
void spbsvx(char* fact, char* uplo, int* n, int* kd, int* nrhs, float* ab, int* ldab, float* afb, int* ldafb, char* equed, float* s, float* b, int* ldb, float* x, int* ldx, float* rcond, float* ferr, float* berr, float* work, int* iwork, int* info);
void spbtrf(const char *uplo, const int *n, const int *kd, float *ab, const int *ldab, int *info);
void spbtrs(const char *uplo, const int *n, const int *kd, const int *nrhs, const float *ab, const int *ldab, float *b,
             const int *ldb, int *info);
void spocon(char *uplo, int *n, float *a, int *lda, float *anorm, float *rcond, float *work, int *iwork, int *info);
void sporfs(char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
void sposv(char *uplo, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, int *info);
void spotri(char *uplo, int *n, float *a, int *lda, int *info);
void sppcon(const char *uplo, const int *n, const float *ap,
        const float *anorm, float *rcond, float *work, int *iwork, int *info);
void sppequ(const char *uplo, const int *n, const float *ap,
        float *s, float *scond, float *amax, int *info);
void spprfs(char *uplo, int *n, int *nrhs, float *ap, float *afp, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
void sppsv(char *uplo, int *n, int *nrhs, float *ap, float *b, int *ldb, int *info);
void sppsvx(char* fact, char* uplo, int* n, int* nrhs, float* ap, float* afp, char* equed, float* s, float* b, int* ldb, float* x, int* ldx, float* rcond, float* ferr, float* berr, float* work, int* iwork, int* info);
void spptrf(const char *uplo, const int *n, float *ap, int *info);
void spptri(const char *uplo, const int *n, float *ap, int *info);
void spptrs(const char *uplo, const int *n, const int *nrhs, const float *ap, float *b, const int *ldb, int *info);
void sptcon(const int *n, const float *d, const float *e,
        const float *anorm, float *rcond, float *work, int *info);
void spteqr(char * compz, int * n, float * d, float * e, float * z, int * ldz, float * work, int * info);
void sptsv(int *n, int *nrhs, float *d, float *e, float *b, int *ldb, int *info);
void sptsvx(char *fact, int *n, int *nrhs, float *d, float *e,
             float *df, float *ef, float *b, int *ldb, float *x, int *ldx,
             float *rcond, float *ferr, float *berr, float *work, int *info);
void ssbev(char *jobz, char *uplo, int *n, int *kd, float *ab, int *ldab,
            float *w, float *z, int *ldz, float *work, int *info);
void ssbevd(char* jobz, char* uplo, int* n, int* kd, float* ab, int* ldab, float* w, float* z, int* ldz, float* work, int* lwork, int* iwork, int* liwork, int* info);
void ssbevx(char* jobz, char* range, char* uplo, int* n, int* kd, float* ab, int* ldab, float* q, int* ldq, float* vl, float* vu, int* il, int* iu, float* abstol, int* m, float* w, float* z, int* ldz, float* work, int* iwork, int* ifail, int* info);
void ssbgv(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb, float *w,
            float *z, int *ldz, float *work, int *info);
void ssbgvd(char *jobz, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb, float *w,
             float *z, int *ldz, float *work, int *lwork, int *iwork, int *liwork, int *info);
void ssbgvx(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, float *ab, int *ldab, float *bb, int *ldbb,
             float *q, int *ldq, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z,
             int *ldz, float *work, int *iwork, int *ifail, int *info);
void ssbtrf(char * uplo, int * n, int * kd, float * ab, int * ldab, int * info);
void sspcon(char * uplo, int * n, const float * ap, const int * ipiv, float * anorm, float * rcond, float * work, int * iwork, int * info);
void sspev(char *jobz, char *uplo, int *n, float *ap, float *w, float *z, int *ldz, float *work, int *info);
void sspevd(char *jobz, char *uplo, int *n, float *ap, float *w, float *z, int *ldz, float *work, int *lwork, int *iwork, int *liwork, int *info);
void sspevx(char *jobz, char *range, char *uplo, int *n, float *ap, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z, int *ldz, float *work, int *iwork, int *ifail, int *info);
void sspgv(int *itype, char *jobz, char *uplo, int *n, float *ap, float *bp, float *w, float *z, int *ldz, float *work, int *info);
void sspgvd(int *itype, char *jobz, char *uplo, int *n, float *ap, float *bp, float *w, float *z, int *ldz, float *work, int *lwork, int *iwork, int *liwork, int *info);
void sspgvx(int *itype, char *jobz, char *range, char *uplo, int *n, float *ap, float *bp, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, float *w, float *z, int *ldz, float *work, int *iwork, int *ifail, int *info);
void ssprfs(char *uplo, int *n, int *nrhs, float *ap, float *afp, int *ipiv, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
void sspsv(char *uplo, int *n, int *nrhs, float *ap, int *ipiv, float *b, int *ldb, int *info);
void sspsvx(char *fact, char *uplo, int *n, int *nrhs, float *ap, float *afp, int *ipiv, float *b, int *ldb, float *x,
             int *ldx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);
void sstegr(char * jobz, char * range, int * n, float * d, float * e, float * vl, float * vu, int * il, int * iu, float * abstol, int * m, float * w, float * z, int * ldz, int * isuppz, float * work, int * lwork, int * iwork, int * liwork, int * info);
void sstevd();
void sstevr(char * jobz, char * range, int * n, float * d, float * e, float * vl, float * vu, int * il, int * iu, float * abstol, int * m, float * w, float * z, int * ldz, int * isuppz, float * work, int * lwork, int * iwork, int * liwork, int * info);
void sstevx();
void ssycon(char * uplo, int * n, float * a, int * lda, int * ipiv, float * anorm, float * rcond, float * work, int * iwork, int * info);
void ssyevd(char *jobz, char *uplo, int *n, float *a, int *lda,
             float *w, float *work, int *lwork, int *iwork, int *liwork, int *info);
void ssyevr(char *jobz, char *range, char *uplo, int *n, float *a, int *lda,
             float *vl, float *vu, int *il, int *iu, float *abstol,
             int *m, float *w, float *z, int *ldz, int *isuppz, float *work, int *lwork,
             int *iwork, int *liwork, int *info);
void ssyevx(char *jobz, char *range, char *uplo, int *n, float *a, int *lda,
             float *vl, float *vu, int *il, int *iu, float *abstol,
             int *m, float *w, float *z, int *ldz, float *work, int *lwork,
             int *iwork, int *ifail, int *info);
void ssygst(int * itype, char * uplo, int * n, float * a, int * lda, const float * b, int * ldb, int * info);
void ssygv(int* itype, char* jobz, char* uplo, int* n, float* a, int* lda, float* b, int* ldb, float* w, float* work, int* lwork, int* info);
void ssygvd(int* itype, char* jobz, char* uplo, int* n, float* a, int* lda, float* b, int* ldb, float* w, float* work, int* lwork, int* iwork, int* liwork, int* info);
void ssygvx(int* itype, char* jobz, char* range, char* uplo, int* n, float* a, int* lda, float* b, int* ldb, float* vl, float* vu, int* il, int* iu, float* abstol, int* m, float* w, float* z, int* ldz, float* work, int* lwork, int* iwork, int* ifail, int* info);
void ssyrfs(char *uplo, int *n, int *nrhs, float *a, int *lda, float *af, int *ldaf, int *ipiv, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
void ssysv(char *uplo, int *n, int *nrhs, float *a, int *lda,
            int *ipiv, float *b, int *ldb, float *work, int *lwork, int *info);
void ssysvx(char *fact, char *uplo, int *n, int *nrhs,
             float *a, int *lda, float *af, int *ldaf, int *ipiv,
             float *b, int *ldb, float *x, int *ldx,
             float *rcond, float *ferr, float *berr,
             float *work, int *lwork, int *iwork, int *info);
void stbcon(char *norm, char *uplo, char *diag, int *n, int *kd, float *ab, int *ldab, float *rcond, float *work, int *iwork, int *info);
void stbrfs(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
void stbsv(const char *uplo, const char *trans, const char *diag,
            const int *n, const int *k, const float *a, const int *lda,
            float *x, const int *incx);
void stbtrs(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, float *ab, int *ldab, float *b, int *ldb, int *info);
void stgevc(char * side, char * howmny, int * select, int * n, const float * s, int * lds, const float * p, int * ldp, float * vl, int * ldvl, float * vr, int * ldvr, int * mm, int * m, float * work, int * info);
void stgexc(int * wantq, int * wantz, int * n, float * a, int * lda, float * b, int * ldb, float * q, int * ldq, float * z, int * ldz, int * ifst, int * ilst, float * work, int * lwork, int * info);
void stgsen(int * ijob, int * wantq, int * wantz, int * select, int * n, float * a, int * lda, float * b, int * ldb, float * alphar, float * alphai, float * beta, float * q, int * ldq, float * z, int * ldz, int * m, float * pl, float * pr, float * dif, float * work, int * lwork, int * iwork, int * liwork, int * info);
void stgsja(char * jobu, char * jobv, char * jobq, int * m, int * p, int * n, int * k, int * l, float * a, int * lda, float * b, int * ldb, float * tola, float * tolb, float * alpha, float * beta, float * u, int * ldu, float * v, int * ldv, float * q, int * ldq, float * work, int * ncycle, int * info);
void stgsna(char * job, char * howmny, int * select, int * n, const float * a, int * lda, const float * b, int * ldb, const float * vl, int * ldvl, const float * vr, int * ldvr, float * s, float * dif, int * mm, int * m, float * work, int * lwork, int * iwork, int * info);
void stgsy2(char * trans, int * ijob, int * m, int * n, const float * a, int * lda, const float * b, int * ldb, float * c, int * ldc, const float * d, int * ldd, const float * e, int * lde, float * f, int * ldf, float * scale, float * rdsum, float * rdscal, int * iwork, int * pq, int * info);
void stgsyl(char * trans, int * ijob, int * m, int * n, const float * a, int * lda, const float * b, int * ldb, float * c, int * ldc, const float * d, int * ldd, const float * e, int * lde, float * f, int * ldf, float * scale, float * dif, float * work, int * lwork, int * iwork, int * info);
void stpcon(char *norm, char *uplo, char *diag, int *n, float *ap, float *rcond, float *work, int *iwork, int *info);
void stptri(const char *uplo, const char *diag, const int *n, float *ap, int *info);
void stptrs(char *uplo, char *trans, char *diag, int *n, int *nrhs, float *ap, float *b, int *ldb, int *info);
void strcon(char *norm, char *uplo, char *diag, int *n, float *a, int *lda, float *rcond, float *work, int *iwork, int *info);
void strevc(char * side, char * howmny, int * select, int * n, const float * t, int * ldt, float * vl, int * ldvl, float * vr, int * ldvr, int * mm, int * m, float * work, int * info);
void strrfs(char *uplo, char *trans, char *diag, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
void strsm(char *side, char *uplo, char *transa, char *diag,
            int *m, int *n,
            float *alpha, const float *a, int *lda,
            float *b, int *ldb);
void stzrzf(int * m, int * n, float * a, int * lda, float * tau, float * work, int * lwork, int * info);
void zbdsqr(char * uplo, int * n, int * ncvt, int * nru, int * ncc, double * d, double * e, double _Complex * vt, int * ldvt, double _Complex * u, int * ldu, double _Complex * c, int * ldc, double * rwork, int * info);
void zgbcon(const char *norm, const int *n, const int *kl,
        const int *ku, const double _Complex *ab, const int *ldab, const int *ipiv,
        const double *anorm, double *rcond, double _Complex *work, int *iwork, int *info);
void zgbequ(int *m, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);
void zgbrfs(char *trans, int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *ldab, double _Complex *afb, int *ldafb, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zgbsv(int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *ldab, int *ipiv, double _Complex *b,
            int *ldb, int *info);
void zgbsvx(char *fact, char *trans, int *n, int *kl, int *ku, int *nrhs,
             double _Complex *ab, int *ldab, double _Complex *afb, int *ldafb, int *ipiv,
             char *equed, double *r_vec, double *c_vec, double _Complex *b, int *ldb,
             double _Complex *x, int *ldx, double *rcond, double *ferr, double *berr,
             double _Complex *work, double *rwork, int *iwork, int *info);
void zgbtrs(const char *trans, const int *n, const int *kl, const int *ku, const int *nrhs, const double _Complex *AB, const int *ldab, const int *ipiv, double _Complex *B, const int *ldb, int *info);
void zgebak(char *job, char *side, int *n, int *ilo, int *ihi, double *scale, int *m, double _Complex *v, int *ldv, int *info);
void zgebal(char *job, int *n, double _Complex *a, int *lda, int *ilo, int *ihi, double *scale, int *info);
void zgebd2(int * m, int * n, double _Complex * a, int * lda, double * d, double * e, double _Complex * tauq, double _Complex * taup, double _Complex * work, int * info);
void zgecon(char *norm, int *n, double _Complex *a, int *lda, double *anorm, double *rcond, double _Complex *work, double *rwork, int *info);
void zgeequ(int *m, int *n, double _Complex *a, int *lda, double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);
void zgeesx(char* jobvs, char* sort, void* select, char* sense, int* n, double _Complex* a, int* lda, int* sdim, double _Complex* w, double _Complex* vs, int* ldvs, double* rconde, double* rcondv, double _Complex* work, int* lwork, double* rwork, int* bwork, int* info);
void zgeevx(char *balanc, char *jobvl, char *jobvr, char *sense,
             int *n, double _Complex *a, int *lda, double _Complex *w,
             double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
             int *ilo, int *ihi, double *scale, double *abnrm, double *rconde,
             double *rcondv, double _Complex *work, int *lwork, double *rwork, int *info);
void zgehd2(int * n, int * ilo, int * ihi, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * info);
void zgehrd(int * n, int * ilo, int * ihi, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zgelq2(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * info);
void zgelqf(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zgels(char* trans, int* m, int* n, int* nrhs, double _Complex* a, int* lda, double _Complex* b, int* ldb, double _Complex* work, int* lwork, int* info);
void zgelsd(int* m, int* n, int* nrhs, double _Complex* a, int* lda, double _Complex* b, int* ldb, double* s, double* rcond, int* rank, double _Complex* work, int* lwork, double* rwork, int* iwork, int* info);
void zgelss(int* m, int* n, int* nrhs, double _Complex* a, int* lda, double _Complex* b, int* ldb, double* s, double* rcond, int* rank, double _Complex* work, int* lwork, double* rwork, int* info);
void zgeql2(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * info);
void zgeqlf(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zgeqp3(int * m, int * n, double _Complex * a, int * lda, int * jpvt, double _Complex * tau, double _Complex * work, int * lwork, double * rwork, int * info);
void zgeqpf(int * m, int * n, double _Complex * a, int * lda, int * jpvt, double _Complex * tau, double _Complex * work, double * rwork, int * info);
void zgerfs(char *trans, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zgerq2(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * info);
void zgerqf(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zgesvx(char* fact, char* trans, int* n, int* nrhs, double _Complex* a, int* lda, double _Complex* af, int* ldaf, int* ipiv, char* equed, double* r, double* c, double _Complex* b, int* ldb, double _Complex* x, int* ldx, double* rcond, double* ferr, double* berr, double _Complex* work, double* rwork, int* info);
void zgges(char* jobvsl, char* jobvsr, char* sort, void* selctg, int* n, double _Complex* a, int* lda, double _Complex* b, int* ldb, int* sdim, double _Complex* alpha, double _Complex* beta, double _Complex* vsl, int* ldvsl, double _Complex* vsr, int* ldvsr, double _Complex* work, int* lwork, double* rwork, int* bwork, int* info);
void zggesx(char* jobvsl, char* jobvsr, char* sort, void* selctg, char* sense, int* n, double _Complex* a, int* lda, double _Complex* b, int* ldb, int* sdim, double _Complex* alpha, double _Complex* beta, double _Complex* vsl, int* ldvsl, double _Complex* vsr, int* ldvsr, double* rconde, double* rcondv, double _Complex* work, int* lwork, double* rwork, int* iwork, int* liwork, int* bwork, int* info);
void zggev(char* jobvl, char* jobvr, int* n, double _Complex* a, int* lda, double _Complex* b, int* ldb, double _Complex* alpha, double _Complex* beta, double _Complex* vl, int* ldvl, double _Complex* vr, int* ldvr, double _Complex* work, int* lwork, double* rwork, int* info);
void zggevx(char* balanc, char* jobvl, char* jobvr, char* sense, int* n, double _Complex* a, int* lda, double _Complex* b, int* ldb, double _Complex* alpha, double _Complex* beta, double _Complex* vl, int* ldvl, double _Complex* vr, int* ldvr, int* ilo, int* ihi, double* lscale, double* rscale, double* abnrm, double* bbnrm, double* rconde, double* rcondv, double _Complex* work, int* lwork, double* rwork, int* iwork, int* bwork, int* info);
void zggglm(int* n, int* m, int* p, double _Complex* a, int* lda, double _Complex* b, int* ldb, double _Complex* d, double _Complex* x, double _Complex* y, double _Complex* work, int* lwork, int* info);
void zgghrd(char * compq, char * compz, int * n, int * ilo, int * ihi, double _Complex * a, int * lda, double _Complex * b, int * ldb, double _Complex * q, int * ldq, double _Complex * z, int * ldz, int * info);
void zgglse(int* m, int* n, int* p, double _Complex* a, int* lda, double _Complex* b, int* ldb, double _Complex* c, double _Complex* d, double _Complex* x, double _Complex* work, int* lwork, int* info);
void zgtcon(const char *norm, const int *n, const double _Complex *dl,
        const double _Complex *d, const double _Complex *du, const double _Complex *du2, const int *ipiv,
        const double *anorm, double *rcond, double _Complex *work, int *info);
void zgtrfs_(char *trans, int *n, int *nrhs, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *dlf, double _Complex *df, double _Complex *duf, double _Complex *du2, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info); void zgtrfs(char *trans, int *n, int *nrhs, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *dlf, double _Complex *df, double _Complex *duf, double _Complex *du2, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zgtsv(int *n, int *nrhs, double _Complex *dl, double _Complex *d, double _Complex *du,
            double _Complex *b, int *ldb, int *info);
void zgtsvx(char *fact, char *trans, int *n, int *nrhs, double _Complex *dl,
             double _Complex *d, double _Complex *du, double _Complex *dlf, double _Complex *df,
             double _Complex *duf, double _Complex *du2, int *ipiv, double _Complex *b, int *ldb,
             double _Complex *x, int *ldx, double *rcond, double *ferr, double *berr,
             double _Complex *work, double *rwork, int *iwork, int *info);
void zgttrf(int *n, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *du2, int *ipiv, int *info);
void zgttrs(const char *trans, const int *n, const int *nrhs, double _Complex *dl, double _Complex *d, double _Complex *du, double _Complex *du2, const int *ipiv, double _Complex *B, const int *ldb, int *info);
void zhbev(char *jobz, char *uplo, int *n, int *kd, double _Complex *ab, int *ldab,
            double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork, int *info);
void zhbevd(char *jobz, char *uplo, int *n, int *kd, double _Complex *ab, int *ldab,
             double *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork,
             double *rwork, int *lrwork, int *iwork, int *liwork, int *info);
void zhbevx(char *jobz, char *range, char *uplo, int *n, int *kd, double _Complex *ab, int *ldab,
             double _Complex *q, int *ldq, double *vl, double *vu, int *il, int *iu, double *abstol,
             int *m, double *w, double _Complex *z, int *ldz, double _Complex *work,
             double *rwork, int *iwork, int *ifail, int *info);
void zhbgv(char *jobz, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab, double _Complex *bb,
            int *ldbb, double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork, int *info);
void zhbgvd(char *jobz, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab, double _Complex *bb,
             int *ldbb, double *w, double _Complex *z, int *ldz, double _Complex *work, int *lwork, double *rwork,
             int *lrwork, int *iwork, int *liwork, int *info);
void zhbgvx(char *jobz, char *range, char *uplo, int *n, int *ka, int *kb, double _Complex *ab, int *ldab,
             double _Complex *bb, int *ldbb, double _Complex *q, int *ldq, double *vl, double *vu, int *il, int *iu,
             double *abstol, int *m, double *w, double _Complex *z, int *ldz, double _Complex *work, double *rwork,
             int *iwork, int *ifail, int *info);
void zhbtrf(char * uplo, int * n, int * kd, double _Complex * ab, int * ldab, int * info);
void zhecon(char * uplo, int * n, double _Complex * a, int * lda, int * ipiv, double * anorm, double * rcond, double _Complex * work, int * info);
void zheevr(char *jobz, char *range, char *uplo, int *n, double _Complex *a, int *lda,
             double *vl, double *vu, int *il, int *iu, double *abstol,
             int *m, double *w, double _Complex *z, int *ldz, int *isuppz,
             double _Complex *work, int *lwork, double *rwork, int *lrwork,
             int *iwork, int *liwork, int *info);
void zhegst(int * itype, char * uplo, int * n, double _Complex * a, int * lda, const double _Complex * b, int * ldb, int * info);
void zherfs(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zhesv(char *uplo, int *n, int *nrhs, _Complex double *a, int *lda,
            int *ipiv, _Complex double *b, int *ldb, _Complex double *work, int *lwork, int *info);
void zhetrf(char * uplo, int * n, double _Complex * a, int * lda, int * ipiv, double _Complex * work, int * lwork, int * info);
void zhetri(char * uplo, int * n, double _Complex * a, int * lda, const int * ipiv, double _Complex * work, int * info);
void zhetrs(char * uplo, int * n, int * nrhs, double _Complex * a, int * lda, int * ipiv, double _Complex * b, int * ldb, int * info);
void zhpcon(char *uplo, int *n, double _Complex *ap, int *ipiv, double *anorm, double *rcond, double _Complex *work, double *rwork, int *info);
void zhprfs(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zhpev(int *n, double _Complex *a, int *lda, int *info);
void zhpevd(int *n, double _Complex *a, int *lda, int *info);
void zhpevx(int *n, double _Complex *a, int *lda, int *info);
void zhpgv(int *n, double _Complex *a, int *lda, int *info);
void zhpgvd(int *n, double _Complex *a, int *lda, int *info);
void zhpgvx(int *n, double _Complex *a, int *lda, int *info);
void zhpr2(const char *uplo, const int *n, const double _Complex *alpha, const double _Complex *x, const int *incx,
            const double _Complex *y, const int *incy, double _Complex *ap);
void zhpsv(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb, int *info);
void zhptrf(char *uplo, int *n, double _Complex *ap, int *ipiv, int *info);
void zhptri(char *uplo, int *n, double _Complex *ap, int *ipiv, double _Complex *work, int *info);
void zhptrs(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb, int *info);
void zlabrd(int * m, int * n, int * nb, double _Complex * a, int * lda, double * d, double * e, double _Complex * tauq, double _Complex * taup, double _Complex * x, int * ldx, double _Complex * y, int * ldy);
void zlacrt(int *n, double _Complex *x, int *incx, double _Complex *y, int *incy);
void zpbcon(const char *uplo, const int *n, const int *kd,
        const double _Complex *ab, const int *ldab, const double *anorm, double *rcond,
        double _Complex *work, int *iwork, int *info);
void zpbequ(const char *uplo, const int *n, const int *kd,
        const double _Complex *ab, const int *ldab, double *s, double *scond, double *amax, int *info);
void zpbrfs_(char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *afb, int *ldafb, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info); void zpbrfs(char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *afb, int *ldafb, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zpbsv(char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *b, int *ldb,
            int *info);
void zpbsvx(char* fact, char* uplo, int* n, int* kd, int* nrhs, double _Complex* ab, int* ldab, double _Complex* afb, int* ldafb, char* equed, double* s, double _Complex* b, int* ldb, double _Complex* x, int* ldx, double* rcond, double* ferr, double* berr, double _Complex* work, double* rwork, int* info);
void zpbtrf(const char *uplo, const int *n, const int *kd, double _Complex *ab, const int *ldab, int *info);
void zpbtrs(const char *uplo, const int *n, const int *kd, const int *nrhs, const double _Complex *ab, const int *ldab,
             double _Complex *b, const int *ldb, int *info);
void zpocon(char * uplo, int * n, double _Complex * a, int * lda, double * anorm, double * rcond, double _Complex * work, double * rwork, int * info);
void zpoequ(const int *n, const double _Complex *a, const int *lda,
        double *s, double *scond, double *amax, int *info);
void zporfs(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zposv(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb, int *info);
void zposvx(char* fact, char* uplo, int* n, int* nrhs, double _Complex* a, int* lda, double _Complex* af, int* ldaf, char* equed, double* s, double _Complex* b, int* ldb, double _Complex* x, int* ldx, double* rcond, double* ferr, double* berr, double _Complex* work, double* rwork, int* info);
void zppcon(char *uplo, int *n, double _Complex *ap, double *anorm, double *rcond, double _Complex *work, double *rwork, int *info);
void zppequ(const char *uplo, const int *n, const double _Complex *ap,
        double *s, double *scond, double *amax, int *info);
void zpprfs(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zppsv(char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *b, int *ldb, int *info);
void zppsvx(char* fact, char* uplo, int* n, int* nrhs, double _Complex* ap, double _Complex* afp, char* equed, double* s, double _Complex* b, int* ldb, double _Complex* x, int* ldx, double* rcond, double* ferr, double* berr, double _Complex* work, double* rwork, int* info);
void zpptrf(const char *uplo, const int *n, double _Complex *ap, int *info);
void zpptri(const char *uplo, const int *n, double _Complex *ap, int *info);
void zpptrs(const char *uplo, const int *n, const int *nrhs, const double _Complex *ap, double _Complex *b,
             const int *ldb, int *info);
void zptcon(const int *n, const double *d, const double _Complex *e,
        const double *anorm, double *rcond, double *work, int *info);
void zptrfs_(char *uplo, int *n, int *nrhs, double *d, double _Complex *e, double *df, double _Complex *ef, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info); void zptrfs(char *uplo, int *n, int *nrhs, double *d, double _Complex *e, double *df, double _Complex *ef, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zptsv(int *n, int *nrhs, double *d, double _Complex *e, double _Complex *b, int *ldb, int *info);
void zptsvx(char *fact, int *n, int *nrhs, double *d, double _Complex *e,
             double *df, double _Complex *ef, double _Complex *b, int *ldb,
             double _Complex *x, int *ldx, double *rcond, double *ferr,
             double *berr, double _Complex *work, int *info);
void zpttrf(int *n, double *d, double _Complex *e, int *info);
void zpttrs(const char *uplo, const int *n, const int *nrhs, const double *d, const double _Complex *e, double _Complex *B, const int *ldb, int *info);
void zrot(const int *n_ptr, double _Complex *zx, const int *incx_ptr, double _Complex *zy, const int *incy_ptr, const double *c_ptr, const double _Complex *s_ptr);
void zspcon(char *uplo, int *n, double _Complex *ap, int *ipiv, double *anorm, double *rcond, double _Complex *work, int *info);
void zspsv(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb, int *info);
void zsptrf(char *uplo, int *n, double _Complex *ap, int *ipiv, int *info);
void zsptri(char *uplo, int *n, double _Complex *ap, int *ipiv, double _Complex *work, int *info);
void zsptrs(char *uplo, int *n, int *nrhs, double _Complex *ap, int *ipiv, double _Complex *b, int *ldb, int *info);
void zstedc(char * compz, int * n, double * d, double * e, double _Complex * z, int * ldz, double _Complex * work, int * lwork, double * rwork, int * lrwork, int * iwork, int * liwork, int * info);
void zstegr(char * jobz, char * range, int * n, double * d, double * e, double * vl, double * vu, int * il, int * iu, double * abstol, int * m, double * w, double _Complex * z, int * ldz, int * isuppz, double * work, int * lwork, int * iwork, int * liwork, int * info);
void zstein(int * n, const double * d, const double * e, int * m, const double * w, const int * iblock, const int * isplit, double _Complex * z, int * ldz, double * work, int * iwork, int * ifail, int * info);
void zsycon(char * uplo, int * n, double _Complex * a, int * lda, int * ipiv, double * anorm, double * rcond, double _Complex * work, int * info);
void zsygst(int * itype, char * uplo, int * n, double _Complex * a, int * lda, const double _Complex * b, int * ldb, int * info);
void zsyrfs(char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *af, int *ldaf, int *ipiv, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void zsysv(char* uplo, int* n, int* nrhs, double _Complex* a, int* lda, int* ipiv, double _Complex* b, int* ldb, double _Complex* work, int* lwork, int* info);
void zsytrd(char * uplo, int * n, double _Complex * a, int * lda, double _Complex * d, double _Complex * e, double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zsytrf(char * uplo, int * n, double _Complex * a, int * lda, int * ipiv, double _Complex * work, int * lwork, int * info);
void zsytri(char * uplo, int * n, double _Complex * a, int * lda, const int * ipiv, double _Complex * work, int * info);
void zsytrs(char * uplo, int * n, int * nrhs, double _Complex * a, int * lda, int * ipiv, double _Complex * b, int * ldb, int * info);
void ztbcon(char * norm, char * uplo, char * diag, int * n, int * kd, double _Complex * ab, int * ldab, double * rcond, double _Complex * work, double * rwork, int * info);
void ztbrfs(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void ztbtrs(char *uplo, char *trans, char *diag, int *n, int *kd, int *nrhs, double _Complex *ab, int *ldab, double _Complex *b, int *ldb, int *info);
void ztgevc(char * side, char * howmny, int * select, int * n, const double _Complex * s, int * lds, const double _Complex * p, int * ldp, double _Complex * vl, int * ldvl, double _Complex * vr, int * ldvr, int * mm, int * m, double _Complex * work, double * rwork, int * info);
void ztgexc(int * wantq, int * wantz, int * n, double _Complex * a, int * lda, double _Complex * b, int * ldb, double _Complex * q, int * ldq, double _Complex * z, int * ldz, int * ifst, int * ilst, int * info);
void ztgsen(int * ijob, int * wantq, int * wantz, int * select, int * n, double _Complex * a, int * lda, double _Complex * b, int * ldb, double _Complex * alpha, double _Complex * beta, double _Complex * q, int * ldq, double _Complex * z, int * ldz, int * m, double * pl, double * pr, double * dif, double _Complex * work, int * lwork, int * iwork, int * liwork, int * info);
void ztgsja(char * jobu, char * jobv, char * jobq, int * m, int * p, int * n, int * k, int * l, double _Complex * a, int * lda, double _Complex * b, int * ldb, double * tola, double * tolb, double * alpha, double * beta, double _Complex * u, int * ldu, double _Complex * v, int * ldv, double _Complex * q, int * ldq, double _Complex * work, int * ncycle, int * info);
void ztgsna(char * job, char * howmny, int * select, int * n, const double _Complex * a, int * lda, const double _Complex * b, int * ldb, const double _Complex * vl, int * ldvl, const double _Complex * vr, int * ldvr, double * s, double * dif, int * mm, int * m, double _Complex * work, int * lwork, int * iwork, int * info);
void ztgsy2(char * trans, int * ijob, int * m, int * n, const double _Complex * a, int * lda, const double _Complex * b, int * ldb, double _Complex * c, int * ldc, const double _Complex * d, int * ldd, const double _Complex * e, int * lde, double _Complex * f, int * ldf, double * scale, double * rdsum, double * rdscal, int * info);
void ztgsyl(char * trans, int * ijob, int * m, int * n, const double _Complex * a, int * lda, const double _Complex * b, int * ldb, double _Complex * c, int * ldc, const double _Complex * d, int * ldd, const double _Complex * e, int * lde, double _Complex * f, int * ldf, double * scale, double * dif, double _Complex * work, int * lwork, int * iwork, int * info);
void ztpcon(char * norm, char * uplo, char * diag, int * n, double _Complex * ap, double * rcond, double _Complex * work, double * rwork, int * info);
void ztptri(const char *uplo, const char *diag, const int *n, double _Complex *ap, int *info);
void ztptrs(char *uplo, char *trans, char *diag, int *n, int *nrhs, double _Complex *ap, double _Complex *b, int *ldb, int *info);
void ztrcon(char *norm, char *uplo, char *diag, int *n, double _Complex *a, int *lda, double *rcond, double _Complex *work, int *info);
void ztrevc(char * side, char * howmny, int * select, int * n, const double _Complex * t, int * ldt, double _Complex * vl, int * ldvl, double _Complex * vr, int * ldvr, int * mm, int * m, double _Complex * work, double * rwork, int * info);
void ztrrfs(char *uplo, char *trans, char *diag, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
void ztzrzf(int * m, int * n, double _Complex * a, int * lda, double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zung2l(int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * info);
void zungbr(char * vect, int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zunghr(int * n, int * ilo, int * ihi, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zungl2(int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * info);
void zunglq(int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zungql(int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zungqr(int *m, int *n, int *k,
             double _Complex *a, int *lda, const double _Complex *tau,
             double _Complex *work, int *lwork, int *info);
void zungr2(int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * info);
void zungrq(int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zungtr(char * uplo, int * n, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * lwork, int * info);
void zunmlq(char * side, char * trans, int * m, int * n, int * k, const double _Complex * a, int * lda, const double _Complex * tau, double _Complex * c, int * ldc, double _Complex * work, int * lwork, int * info);
void zunmql(char * side, char * trans, int * m, int * n, int * k, const double _Complex * a, int * lda, const double _Complex * tau, double _Complex * c, int * ldc, double _Complex * work, int * lwork, int * info);
void zunmr3(char * side, char * trans, int * m, int * n, int * k, int * l, const double _Complex * a, int * lda, const double _Complex * tau, double _Complex * c, int * ldc, double _Complex * work, int * info);
void zunmrq(char * side, char * trans, int * m, int * n, int * k, const double _Complex * a, int * lda, const double _Complex * tau, double _Complex * c, int * ldc, double _Complex * work, int * lwork, int * info);
void zunmrz(char * side, char * trans, int * m, int * n, int * k, int * l, const double _Complex * a, int * lda, const double _Complex * tau, double _Complex * c, int * ldc, double _Complex * work, int * lwork, int * info);
/* === End auto-generated === */


/* Auto-generated no-underscore LAPACK C aliases */
void cgesv(int *n, int *nrhs, _Complex float *a, int *lda, int *ipiv, _Complex float *b, int *ldb, int *info);
void csteqr(char *compz, int *n, float *d, float *e, float _Complex *z, int *ldz, float *work, int *info);
void dgesv(int *n, int *nrhs, double *a, int *lda, int *ipiv, double *b, int *ldb, int *info);
void dsteqr(char *compz, int *n, double *d, double *e, double *z, int *ldz, double *work, int *info);
void sgesv(int *n, int *nrhs, float *a, int *lda, int *ipiv, float *b, int *ldb, int *info);
void ssteqr(char *compz, int *n, float *d, float *e, float *z, int *ldz, float *work, int *info);
void zgesv(int *n, int *nrhs, _Complex double *a, int *lda, int *ipiv, _Complex double *b, int *ldb, int *info);
void zsteqr(char *compz, int *n, double *d, double *e, double _Complex *z, int *ldz, double *work, int *info);
/* end Auto-generated no-underscore LAPACK C aliases */

/* Non-void return type LAPACK aliases (norm, machine param functions) */
double clangb(char *norm, char *uplo, int *n, float _Complex *a, int *lda);
float clanhe(char *norm, char *uplo, int *n, float_complex *a, int *lda, float *work);
float clansy(char *norm, char *uplo, int *n, float_complex *a, int *lda, float *work);
double clantb(char *norm, char *uplo, int *n, float _Complex *a, int *lda);
double clantp(char *norm, char *uplo, int *n, float _Complex *a, int *lda);
double dlamch(const char *cmach);
double dlangb(char *norm, char *uplo, int *n, double *a, int *lda);
double dlansb(char *norm, char *uplo, int *n, int *k, double *ab, int *ldab, double *work);
double dlansp(char *norm, char *uplo, int *n, double *ap, double *work);
double dlansy(const char *norm, const char *uplo, const int *n, const double *A, const int *lda, double *work);
double dlantb(char *norm, char *uplo, int *n, double *a, int *lda);
double dlantp(char *norm, char *uplo, int *n, double *a, int *lda);
double dlantr(const char *norm, const char *uplo, const char *diag, const int *m, const int *n, const double *A, const int *lda, double *work);
double dlapy2(double *x, double *y);
double dlapy3(double *x, double *y, double *z);
int dlasq6(int *i0, int *n0, double *z, int *pp);
float slamch(const char *cmach);
float slangb(char *norm, char *uplo, int *n, float *a, int *lda);
float slansb(char *norm, char *uplo, int *n, int *k, float *ab, int *ldab, float *work);
float slansp(char *norm, char *uplo, int *n, float *ap, float *work);
float slansy(const char *norm, const char *uplo, const int *n, const float *A, const int *lda, float *work);
float slantb(char *norm, char *uplo, int *n, float *a, int *lda);
float slantp(char *norm, char *uplo, int *n, float *a, int *lda);
float slantr(char *norm, char *uplo, char *diag, int *m, int *n, float *a, int *lda, float *work);
float slapy2(float *x, float *y);
float slapy3(float *x, float *y, float *z);
int slasq6(int *i0, int *n0, float *z, int *pp);
double zlangb(char *norm, char *uplo, int *n, double _Complex *a, int *lda);
double zlanhb(char *norm, char *uplo, int *n, int *k, double _Complex *ab, int *ldab, double *work);
double zlanhp(char *norm, char *uplo, int *n, double _Complex *ap, double *work);
double zlanhs(char *norm, int *n, double _Complex *a, int *lda, double *work);
double zlansb(char *norm, char *uplo, int *n, int *k, double _Complex *ab, int *ldab, double *work);
double zlansp(char *norm, char *uplo, int *n, double _Complex *ap, double *work);
double zlantb(char *norm, char *uplo, int *n, double _Complex *a, int *lda);
double zlantp(char *norm, char *uplo, int *n, double _Complex *a, int *lda);
double zlantr(char *norm, char *uplo, char *diag, int *m, int *n, double _Complex *a, int *lda, double *work);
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






