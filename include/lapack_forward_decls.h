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
void dgees_(char *jobvs, char *sort, int (*select)(const double *, const double *), char *sense, int *n, double *a,
            int *lda, int *sdim, double *wr, double *wi, double *vs, int *ldvs, double *work, int *lwork, int *bwork,
            int *info);
void sgees_(char *jobvs, char *sort, int (*select)(const float *, const float *), char *sense, int *n, float *a,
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

#endif /* LAPACK_FORWARD_DECLS_H */

