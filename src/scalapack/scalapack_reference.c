/*
 * scalapack_reference.c - ScaLAPACK Reference Implementation
 * 
 * Single-node reference for ScaLAPACK distributed linear algebra.
 * All operations delegate to local BLAS and LAPACK equivalents, treating
 * the distributed arrays as local column-major matrices.
 * 
 * Design: No MPI, no actual distribution. This provides API compatibility
 * for testing and serves as a correctness oracle for single-process cases.
 */

#include "scalapack_reference.h"
#include "blas_l1_reference.h"
#include "blas_l2_reference.h"
#include "blas_l3_reference.h"
#include "lapack_drivers_reference.h"
#include "lapack_computational_reference.h"
#include "lapack_auxiliary_reference.h"
#include <string.h>
#include "complex_math_builtins.h"

/* Forward declarations for BLAS/LAPACK Fortran wrappers not in headers */
extern void sswap_(int *n, float *x, int *incx, float *y, int *incy);
extern void dswap_(int *n, double *x, int *incx, double *y, int *incy);
extern void cswap_(int *n, float _Complex *x, int *incx, float _Complex *y, int *incy);
extern void zswap_(int *n, double _Complex *x, int *incx, double _Complex *y, int *incy);

extern void sscal_(int *n, float *alpha, float *x, int *incx);
extern void dscal_(int *n, double *alpha, double *x, int *incx);
extern void cscal_(int *n, float _Complex *alpha, float _Complex *x, int *incx);
extern void zscal_(int *n, double _Complex *alpha, double _Complex *x, int *incx);

extern void scopy_(int *n, const float *x, int *incx, float *y, int *incy);
extern void dcopy_(int *n, const double *x, int *incx, double *y, int *incy);
extern void ccopy_(int *n, const float _Complex *x, int *incx, float _Complex *y, int *incy);
extern void zcopy_(int *n, const double _Complex *x, int *incx, double _Complex *y, int *incy);

extern void saxpy_(int *n, float *alpha, const float *x, int *incx, float *y, int *incy);
extern void daxpy_(int *n, double *alpha, const double *x, int *incx, double *y, int *incy);
extern void caxpy_(int *n, float _Complex *alpha, const float _Complex *x, int *incx, float _Complex *y, int *incy);
extern void zaxpy_(int *n, double _Complex *alpha, const double _Complex *x, int *incx, double _Complex *y, int *incy);

extern float sdot_(int *n, const float *x, int *incx, const float *y, int *incy);
extern double ddot_(int *n, const double *x, int *incx, const double *y, int *incy);
extern float _Complex cdotu_(const int *n, const float _Complex *x, const int *incx, const float _Complex *y, const int *incy);
extern double _Complex zdotu_(const int *n, const double _Complex *x, const int *incx, const double _Complex *y, const int *incy);
extern float _Complex cdotc_(const int *n, const float _Complex *x, const int *incx, const float _Complex *y, const int *incy);
extern double _Complex zdotc_(const int *n, const double _Complex *x, const int *incx, const double _Complex *y, const int *incy);

extern float snrm2_(const int *n, const float *x, const int *incx);
extern double dnrm2_(const int *n, const double *x, const int *incx);
extern float scnrm2_(const int *n, const float _Complex *x, const int *incx);
extern double dznrm2_(const int *n, const double _Complex *x, const int *incx);

extern float sasum_(int *n, const float *x, int *incx);
extern double dasum_(int *n, const double *x, int *incx);
extern float scasum_(int *n, const float _Complex *x, int *incx);
extern double dzasum_(int *n, const double _Complex *x, int *incx);

extern  int isamax_(int *n, const float *x, int *incx);
extern int idamax_(int *n, const double *x, int *incx);
extern int icamax_(int *n, const float _Complex *x, int *incx);
extern int izamax_(int *n, const double _Complex *x, int *incx);

/* BLAS Level 2 */
extern void sgemv_(const char *trans, int *m, int *n, float *alpha, const float *a, int *lda,
                   const float *x, int *incx, float *beta, float *y, int *incy);
extern void dgemv_(const char *trans, int *m, int *n, double *alpha, const double *a, int *lda,
                   const double *x, int *incx, double *beta, double *y, int *incy);
extern void cgemv_(const char *trans, int *m, int *n, float _Complex *alpha, const float _Complex *a, int *lda,
                   const float _Complex *x, int *incx, float _Complex *beta, float _Complex *y, int *incy);
extern void zgemv_(const char *trans, int *m, int *n, double _Complex *alpha, const double _Complex *a, int *lda,
                   const double _Complex *x, int *incx, double _Complex *beta, double _Complex *y, int *incy);

extern void ssymv_(const char *uplo, int *n, float *alpha, const float *a, int *lda,
                   const float *x, int *incx, float *beta, float *y, int *incy);
extern void dsymv_(const char *uplo, int *n, double *alpha, const double *a, int *lda,
                   const double *x, int *incx, double *beta, double *y, int *incy);
extern void chemv_(const char *uplo, int *n, float _Complex *alpha, const float _Complex *a, int *lda,
                   const float _Complex *x, int *incx, float _Complex *beta, float _Complex *y, int *incy);
extern void zhemv_(const char *uplo, int *n, double _Complex *alpha, const double _Complex *a, int *lda,
                   const double _Complex *x, int *incx, double _Complex *beta, double _Complex *y, int *incy);

extern void strmv_(const char *uplo, const char *trans, const char *diag, int *n,
                   const float *a, int *lda, float *x, int *incx);
extern void dtrmv_(const char *uplo, const char *trans, const char *diag, int *n,
                   const double *a, int *lda, double *x, int *incx);
extern void ctrmv_(const char *uplo, const char *trans, const char *diag, int *n,
                   const float _Complex *a, int *lda, float _Complex *x, int *incx);
extern void ztrmv_(const char *uplo, const char *trans, const char *diag, int *n,
                   const double _Complex *a, int *lda, double _Complex *x, int *incx);

extern void strsv_(const char *uplo, const char *trans, const char *diag, int *n,
                   const float *a, int *lda, float *x, int *incx);
extern void dtrsv_(const char *uplo, const char *trans, const char *diag, int *n,
                   const double *a, int *lda, double *x, int *incx);
extern void ctrsv_(const char *uplo, const char *trans, const char *diag, int *n,
                   const float _Complex *a, int *lda, float _Complex *x, int *incx);
extern void ztrsv_(const char *uplo, const char *trans, const char *diag, int *n,
                   const double _Complex *a, int *lda, double _Complex *x, int *incx);

extern void sger_(int *m, int *n, float *alpha, const float *x, int *incx,
                  const float *y, int *incy, float *a, int *lda);
extern void dger_(int *m, int *n, double *alpha, const double *x, int *incx,
                  const double *y, int *incy, double *a, int *lda);
extern void cgeru_(int *m, int *n, float _Complex *alpha, const float _Complex *x, int *incx,
                   const float _Complex *y, int *incy, float _Complex *a, int *lda);
extern void zgeru_(int *m, int *n, double _Complex *alpha, const double _Complex *x, int *incx,
                   const double _Complex *y, int *incy, double _Complex *a, int *lda);
extern void cgerc_(int *m, int *n, float _Complex *alpha, const float _Complex *x, int *incx,
                   const float _Complex *y, int *incy, float _Complex *a, int *lda);
extern void zgerc_(int *m, int *n, double _Complex *alpha, const double _Complex *x, int *incx,
                   const double _Complex *y, int *incy, double _Complex *a, int *lda);

extern void ssyr_(const char *uplo, int *n, float *alpha, const float *x, int *incx, float *a, int *lda);
extern void dsyr_(const char *uplo, int *n, double *alpha, const double *x, int *incx, double *a, int *lda);
extern void cher_(const char *uplo, int *n, float *alpha, const float _Complex *x, int *incx, float _Complex *a, int *lda);
extern void zher_(const char *uplo, int *n, double *alpha, const double _Complex *x, int *incx, double _Complex *a, int *lda);

extern void ssyr2_(const char *uplo, int *n, float *alpha, const float *x, int *incx,
                   const float *y, int *incy, float *a, int *lda);
extern void dsyr2_(const char *uplo, int *n, double *alpha, const double *x, int *incx,
                   const double *y, int *incy, double *a, int *lda);
extern void cher2_(const char *uplo, int *n, float _Complex *alpha, const float _Complex *x, int *incx,
                   const float _Complex *y, int *incy, float _Complex *a, int *lda);
extern void zher2_(const char *uplo, int *n, double _Complex *alpha, const double _Complex *x, int *incx,
                   const double _Complex *y, int *incy, double _Complex *a, int *lda);

/* BLAS Level 3 */
extern void sgemm_(const char *transa, const char *transb, int *m, int *n, int *k,
                   float *alpha, const float *a, int *lda, const float *b, int *ldb,
                   float *beta, float *c, int *ldc);
extern void dgemm_(const char *transa, const char *transb, int *m, int *n, int *k,
                   double *alpha, const double *a, int *lda, const double *b, int *ldb,
                   double *beta, double *c, int *ldc);
extern void cgemm_(const char *transa, const char *transb, int *m, int *n, int *k,
                   float _Complex *alpha, const float _Complex *a, int *lda, const float _Complex *b, int *ldb,
                   float _Complex *beta, float _Complex *c, int *ldc);
extern void zgemm_(const char *transa, const char *transb, int *m, int *n, int *k,
                   double _Complex *alpha, const double _Complex *a, int *lda, const double _Complex *b, int *ldb,
                   double _Complex *beta, double _Complex *c, int *ldc);

extern void ssymm_(const char *side, const char *uplo, int *m, int *n,
                   float *alpha, const float *a, int *lda, const float *b, int *ldb,
                   float *beta, float *c, int *ldc);
extern void dsymm_(const char *side, const char *uplo, int *m, int *n,
                   double *alpha, const double *a, int *lda, const double *b, int *ldb,
                   double *beta, double *c, int *ldc);
extern void chemm_(const char *side, const char *uplo, int *m, int *n,
                   float _Complex *alpha, const float _Complex *a, int *lda, const float _Complex *b, int *ldb,
                   float _Complex *beta, float _Complex *c, int *ldc);
extern void zhemm_(const char *side, const char *uplo, int *m, int *n,
                   double _Complex *alpha, const double _Complex *a, int *lda, const double _Complex *b, int *ldb,
                   double _Complex *beta, double _Complex *c, int *ldc);

extern void ssyrk_(const char *uplo, const char *trans, int *n, int *k,
                   float *alpha, const float *a, int *lda, float *beta, float *c, int *ldc);
extern void dsyrk_(const char *uplo, const char *trans, int *n, int *k,
                   double *alpha, const double *a, int *lda, double *beta, double *c, int *ldc);
extern void cherk_(const char *uplo, const char *trans, int *n, int *k,
                   float *alpha, const float _Complex *a, int *lda, float *beta, float _Complex *c, int *ldc);
extern void zherk_(const char *uplo, const char *trans, int *n, int *k,
                  double *alpha, const double _Complex *a, int *lda, double *beta, double _Complex *c, int *ldc);

extern void ssyr2k_(const char *uplo, const char *trans, int *n, int *k,
                    float *alpha, const float *a, int *lda, const float *b, int *ldb,
                    float *beta, float *c, int *ldc);
extern void dsyr2k_(const char *uplo, const char *trans, int *n, int *k,
                    double *alpha, const double *a, int *lda, const double *b, int *ldb,
                    double *beta, double *c, int *ldc);
extern void cher2k_(const char *uplo, const char *trans, int *n, int *k,
                    float _Complex *alpha, const float _Complex *a, int *lda, const float _Complex *b, int *ldb,
                    float *beta, float _Complex *c, int *ldc);
extern void zher2k_(const char *uplo, const char *trans, int *n, int *k,
                    double _Complex *alpha, const double _Complex *a, int *lda, const double _Complex *b, int *ldb,
                    double *beta, double _Complex *c, int *ldc);

extern void strmm_(const char *side, const char *uplo, const char *trans, const char *diag,
                   int *m, int *n, float *alpha, const float *a, int *lda, float *b, int *ldb);
extern void dtrmm_(const char *side, const char *uplo, const char *trans, const char *diag,
                   int *m, int *n, double *alpha, const double *a, int *lda, double *b, int *ldb);
extern void ctrmm_(const char *side, const char *uplo, const char *trans, const char *diag,
                   int *m, int *n, float _Complex *alpha, const float _Complex *a, int *lda, float _Complex *b, int *ldb);
extern void ztrmm_(const char *side, const char *uplo, const char *trans, const char *diag,
                   int *m, int *n, double _Complex *alpha, const double _Complex *a, int *lda, double _Complex *b, int *ldb);

extern void strsm_(const char *side, const char *uplo, const char *trans, const char *diag,
                   int *m, int *n, float *alpha, const float *a, int *lda, float *b, int *ldb);
extern void dtrsm_(const char *side, const char *uplo, const char *trans, const char *diag,
                   int *m, int *n, double *alpha, const double *a, int *lda, double *b, int *ldb);
extern void ctrsm_(const char *side, const char *uplo, const char *trans, const char *diag,
                   int *m, int *n, float _Complex *alpha, const float _Complex *a, int *lda, float _Complex *b, int *ldb);
extern void ztrsm_(const char *side, const char *uplo, const char *trans, const char *diag,
                   int *m, int *n, double _Complex *alpha, const double _Complex *a, int *lda, double _Complex *b, int *ldb);

/* LAPACK Drivers */
extern void sgesv_(int *n, int *nrhs, float *a, int *lda, int *ipiv, float *b, int *ldb, int *info);
extern void dgesv_(int *n, int *nrhs, double *a, int *lda, int *ipiv, double *b, int *ldb, int *info);
extern void cgesv_(int *n, int *nrhs, float _Complex *a, int *lda, int *ipiv, float _Complex *b, int *ldb, int *info);
extern void zgesv_(int *n, int *nrhs, double _Complex *a, int *lda, int *ipiv, double _Complex *b, int *ldb, int *info);

extern void sposv_(const char *uplo, int *n, int *nrhs, float *a, int *lda, float *b, int *ldb, int *info);
extern void dposv_(const char *uplo, int *n, int *nrhs, double *a, int *lda, double *b, int *ldb, int *info);
extern void cposv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *lda, float _Complex *b, int *ldb, int *info);
extern void zposv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *lda, double _Complex *b, int *ldb, int *info);

extern void sgels_(const char *trans, int *m, int *n, int *nrhs,
                   float *a, int *lda, float *b, int *ldb, float *work, int *lwork, int *info);
extern void dgels_(const char *trans, int *m, int *n, int *nrhs,
                   double *a, int *lda, double *b, int *ldb, double *work, int *lwork, int *info);
extern void cgels_(const char *trans, int *m, int *n, int *nrhs,
                   float _Complex *a, int *lda, float _Complex *b, int *ldb, float _Complex *work, int *lwork, int *info);
extern void zgels_(const char *trans, int *m, int *n, int *nrhs,
                   double _Complex *a, int *lda, double _Complex *b, int *ldb, double _Complex *work, int *lwork, int *info);

extern void ssyev_(const char *jobz, const char *uplo, int *n, float *a, int *lda, float *w,
                   float *work, int *lwork, int *info);
extern void dsyev_(const char *jobz, const char *uplo, int *n, double *a, int *lda, double *w,
                   double *work, int *lwork, int *info);
extern void cheev_(const char *jobz, const char *uplo, int *n, float _Complex *a, int *lda, float *w,
                   float _Complex *work, int *lwork, float *rwork, int *info);
extern void zheev_(const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda, double *w,
                   double _Complex *work, int *lwork, double *rwork, int *info);

extern void sgesvd_(const char *jobu, const char *jobvt, int *m, int *n, float *a, int *lda,
                    float *s, float *u, int *ldu, float *vt, int *ldvt, float *work, int *lwork, int *info);
extern void dgesvd_(const char *jobu, const char *jobvt, int *m, int *n, double *a, int *lda,
                    double *s, double *u, int *ldu, double *vt, int *ldvt, double *work, int *lwork, int *info);
extern void cgesvd_(const char *jobu, const char *jobvt, int *m, int *n, float _Complex *a, int *lda,
                    float *s, float _Complex *u, int *ldu, float _Complex *vt, int *ldvt,
                    float _Complex *work, int *lwork, float *rwork, int *info);
extern void zgesvd_(const char *jobu, const char *jobvt, int *m, int *n, double _Complex *a, int *lda,
                    double *s, double _Complex *u, int *ldu, double _Complex *vt, int *ldvt,
                    double _Complex *work, int *lwork, double *rwork, int *info);

/* LAPACK Computational */
extern void sgetrf_(int *m, int *n, float *a, int *lda, int *ipiv, int *info);
extern void dgetrf_(int *m, int *n, double *a, int *lda, int *ipiv, int *info);
extern void cgetrf_(int *m, int *n, float _Complex *a, int *lda, int *ipiv, int *info);
extern void zgetrf_(int *m, int *n, double _Complex *a, int *lda, int *ipiv, int *info);

extern void spotrf_(const char *uplo, int *n, float *a, int *lda, int *info);
extern void dpotrf_(const char *uplo, int *n, double *a, int *lda, int *info);
extern void cpotrf_(const char *uplo, int *n, float _Complex *a, int *lda, int *info);
extern void zpotrf_(const char *uplo, int *n, double _Complex *a, int *lda, int *info);

extern void sgeqrf_(int *m, int *n, float *a, int *lda, float *tau, float *work, int *lwork, int *info);
extern void dgeqrf_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
extern void cgeqrf_(int *m, int *n, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void zgeqrf_(int *m, int *n, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work, int *lwork, int *info);

extern void sgetrs_(const char *trans, int *n, int *nrhs, const float *a, int *lda, const int *ipiv, float *b, int *ldb, int *info);
extern void dgetrs_(const char *trans, int *n, int *nrhs, const double *a, int *lda, const int *ipiv, double *b, int *ldb, int *info);
extern void cgetrs_(const char *trans, int *n, int *nrhs, const float _Complex *a, int *lda, const int *ipiv, float _Complex *b, int *ldb, int *info);
extern void zgetrs_(const char *trans, int *n, int *nrhs, const double _Complex *a, int *lda, const int *ipiv, double _Complex *b, int *ldb, int *info);

extern void spotrs_(const char *uplo, int *n, int *nrhs, const float *a, int *lda, float *b, int *ldb, int *info);
extern void dpotrs_(const char *uplo, int *n, int *nrhs, const double *a, int *lda, double *b, int *ldb, int *info);
extern void cpotrs_(const char *uplo, int *n, int *nrhs, const float _Complex *a, int *lda, float _Complex *b, int *ldb, int *info);
extern void zpotrs_(const char *uplo, int *n, int *nrhs, const double _Complex *a, int *lda, double _Complex *b, int *ldb, int *info);

extern void sgetri_(int *n, float *a, int *lda, const int *ipiv, float *work, int *lwork, int *info);
extern void dgetri_(int *n, double *a, int *lda, const int *ipiv, double *work, int *lwork, int *info);
extern void cgetri_(int *n, float _Complex *a, int *lda, const int *ipiv, float _Complex *work, int *lwork, int *info);
extern void zgetri_(int *n, double _Complex *a, int *lda, const int *ipiv, double _Complex *work, int *lwork, int *info);

extern void sorgqr_(int *m, int *n, int *k, float *a, int *lda, const float *tau, float *work, int *lwork, int *info);
extern void dorgqr_(int *m, int *n, int *k, double *a, int *lda, const double *tau, double *work, int *lwork, int *info);
extern void cungqr_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void zungqr_(int *m, int *n, int *k, double _Complex *a, int *lda, const double _Complex *tau, double _Complex *work, int *lwork, int *info);

extern void ssytrd_(const char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, float *work, int *lwork, int *info);
extern void dsytrd_(const char *uplo, int *n, double *a, int *lda, double *d, double *e, double *tau, double *work, int *lwork, int *info);
extern void chetrd_(const char *uplo, int *n, float _Complex *a, int *lda, float *d, float *e, float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void zhetrd_(const char *uplo, int *n, double _Complex *a, int *lda, double *d, double *e, double _Complex *tau, double _Complex *work, int *lwork, int *info);

/* LAPACK Auxiliary */
extern void sgeequ_(int *m, int *n, const float *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);
extern void dgeequ_(int *m, int *n, const double *a, int *lda, double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);
extern void cgeequ_(int *m, int *n, const float _Complex *a, int *lda, float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);
extern void zgeequ_(int *m, int *n, const double _Complex *a, int *lda, double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);

extern void sgecon_(const char *norm, int *n, const float *a, int *lda, float *anorm, float *rcond, float *work, int *iwork, int *info);
extern void dgecon_(const char *norm, int *n, const double *a, int *lda, double *anorm, double *rcond, double *work, int *iwork, int *info);
extern void cgecon_(const char *norm, int *n, const float _Complex *a, int *lda, float *anorm, float *rcond, float _Complex *work, float *rwork, int *info);
extern void zgecon_(const char *norm, int *n, const double _Complex *a, int *lda, double *anorm, double *rcond, double _Complex *work, double *rwork, int *info);

extern void sgerfs_(const char *trans, int *n, int *nrhs, const float *a, int *lda, const float *af, int *ldaf, const int *ipiv,
                    const float *b, int *ldb, float *x, int *ldx, float *ferr, float *berr, float *work, int *iwork, int *info);
extern void dgerfs_(const char *trans, int *n, int *nrhs, const double *a, int *lda, const double *af, int *ldaf, const int *ipiv,
                    const double *b, int *ldb, double *x, int *ldx, double *ferr, double *berr, double *work, int *iwork, int *info);
extern void cgerfs_(const char *trans, int *n, int *nrhs, const float _Complex *a, int *lda, const float _Complex *af, int *ldaf, const int *ipiv,
                    const float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *ferr, float *berr, float _Complex *work, float *rwork, int *iwork, int *info);
extern void zgerfs_(const char *trans, int *n, int *nrhs, const double _Complex *a, int *lda, const double _Complex *af, int *ldaf, const int *ipiv,
                    const double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *ferr, double *berr, double _Complex *work, double *rwork, int *iwork, int *info);

/* Complex symmetric BLAS Level 2/3 (Batch 7 extensions) */
extern void csymm_(const char *side, const char *uplo, int *m, int *n,
                   float _Complex *alpha, const float _Complex *a, int *lda,
                   const float _Complex *b, int *ldb,
                   float _Complex *beta, float _Complex *c, int *ldc);
extern void zsymm_(const char *side, const char *uplo, int *m, int *n,
                   double _Complex *alpha, const double _Complex *a, int *lda,
                   const double _Complex *b, int *ldb,
                   double _Complex *beta, double _Complex *c, int *ldc);
extern void csymv_(const char *uplo, int *n, float _Complex *alpha,
                   const float _Complex *a, int *lda,
                   const float _Complex *x, int *incx,
                   float _Complex *beta, float _Complex *y, int *incy);
extern void zsymv_(const char *uplo, int *n, double _Complex *alpha,
                   const double _Complex *a, int *lda,
                   const double _Complex *x, int *incx,
                   double _Complex *beta, double _Complex *y, int *incy);
extern void csyr_(const char *uplo, int *n, float _Complex *alpha,
                  const float _Complex *x, int *incx, float _Complex *a, int *lda);
extern void zsyr_(const char *uplo, int *n, double _Complex *alpha,
                  const double _Complex *x, int *incx, double _Complex *a, int *lda);
extern void csyr2_(const char *uplo, int *n, float _Complex *alpha,
                   const float _Complex *x, int *incx,
                   const float _Complex *y, int *incy, float _Complex *a, int *lda);
extern void zsyr2_(const char *uplo, int *n, double _Complex *alpha,
                   const double _Complex *x, int *incx,
                   const double _Complex *y, int *incy, double _Complex *a, int *lda);
extern void csyrk_(const char *uplo, const char *trans, int *n, int *k,
                   float _Complex *alpha, const float _Complex *a, int *lda,
                   float _Complex *beta, float _Complex *c, int *ldc);
extern void zsyrk_(const char *uplo, const char *trans, int *n, int *k,
                   double _Complex *alpha, const double _Complex *a, int *lda,
                   double _Complex *beta, double _Complex *c, int *ldc);
extern void csyr2k_(const char *uplo, const char *trans, int *n, int *k,
                    float _Complex *alpha, const float _Complex *a, int *lda,
                    const float _Complex *b, int *ldb,
                    float _Complex *beta, float _Complex *c, int *ldc);
extern void zsyr2k_(const char *uplo, const char *trans, int *n, int *k,
                    double _Complex *alpha, const double _Complex *a, int *lda,
                    const double _Complex *b, int *ldb,
                    double _Complex *beta, double _Complex *c, int *ldc);

/* =========================================================================
 * BLACS Context Management (no-op stubs)
 * ========================================================================= */

void blacs_get_(int *icontxt, int *what, int *val) {
    (void)what;
    if (icontxt) *icontxt = 0;
    if (val) *val = 0;
}

void blacs_gridinit_(int *icontxt, const char *order, int *nprow, int *npcol) {
    (void)icontxt; (void)order;
    if (nprow) *nprow = 1;
    if (npcol) *npcol = 1;
}

void blacs_gridinfo_(int *icontxt, int *nprow, int *npcol, int *myrow, int *mycol) {
    (void)icontxt;
    if (nprow) *nprow = 1;
    if (npcol) *npcol = 1;
    if (myrow) *myrow = 0;
    if (mycol) *mycol = 0;
}

void blacs_gridexit_(int *icontxt) {
    (void)icontxt; /* no-op */
}

void blacs_exit_(int *cont) {
    (void)cont; /* no-op */
}

/* =========================================================================
 * Descriptor Utilities
 * ========================================================================= */

void descinit_(int *desc, int *m, int *n, int *mb, int *nb,
               int *irsrc, int *icsrc, int *ictxt, int *lld, int *info) {
    if (!desc || !m || !n || !lld || !info) {
        if (info) *info = -1;
        return;
    }
    
    /* Standard 9-element descriptor */
    desc[0] = 1;            /* DTYPE: dense matrix */
    desc[1] = *ictxt;       /* CTXT */
    desc[2] = *m;           /* M: global rows */
    desc[3] = *n;           /* N: global columns */
    desc[4] = *mb;          /* MB: row block size */
    desc[5] = *nb;          /* NB: column block size */
    desc[6] = *irsrc;       /* RSRC */
    desc[7] = *icsrc;       /* CSRC */
    desc[8] = *lld;         /* LLD: local leading dimension */
    
    *info = 0;
}

int numroc_(int *n, int *nb, int *iproc, int *isrcproc, int *nprocs) {
    (void)nb; (void)iproc; (void)isrcproc; (void)nprocs;
    /* Single process: local size = global size */
    /* In real ScaLAPACK, this would compute distributed block size */
    return *n;
}

/* =========================================================================
 * PBLAS LEVEL 1 - Vector operations delegating to BLAS Level 1
 * ========================================================================= */

/* SWAP */
void psswap_(int *n, float *x, int *ix, int *jx, int *descx, int *incx,
             float *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    sswap_(n, x, incx, y, incy);
}

void pdswap_(int *n, double *x, int *ix, int *jx, int *descx, int *incx,
             double *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    dswap_(n, x, incx, y, incy);
}

void pcswap_(int *n, float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    cswap_(n, x, incx, y, incy);
}

void pzswap_(int *n, double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    zswap_(n, x, incx, y, incy);
}

/* SCAL */
void psscal_(int *n, float *alpha, float *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    sscal_(n, alpha, x, incx);
}

void pdscal_(int *n, double *alpha, double *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    dscal_(n, alpha, x, incx);
}

void pcscal_(int *n, float _Complex *alpha, float _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    cscal_(n, alpha, x, incx);
}

void pzscal_(int *n, double _Complex *alpha, double _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    zscal_(n, alpha, x, incx);
}

/* COPY */
void pscopy_(int *n, const float *x, int *ix, int *jx, int *descx, int *incx,
             float *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    scopy_(n, x, incx, y, incy);
}

void pdcopy_(int *n, const double *x, int *ix, int *jx, int *descx, int *incx,
             double *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    dcopy_(n, x, incx, y, incy);
}

void pccopy_(int *n, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    ccopy_(n, x, incx, y, incy);
}

void pzcopy_(int *n, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    zcopy_(n, x, incx, y, incy);
}

/* AXPY */
void psaxpy_(int *n, float *alpha, const float *x, int *ix, int *jx, int *descx, int *incx,
             float *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    saxpy_(n, alpha, x, incx, y, incy);
}

void pdaxpy_(int *n, double *alpha, const double *x, int *ix, int *jx, int *descx, int *incx,
             double *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    daxpy_(n, alpha, x, incx, y, incy);
}

void pcaxpy_(int *n, float _Complex *alpha, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    caxpy_(n, alpha, x, incx, y, incy);
}

void pzaxpy_(int *n, double _Complex *alpha, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    zaxpy_(n, alpha, x, incx, y, incy);
}

/* DOT */
void psdot_(int *n, float *dot, const float *x, int *ix, int *jx, int *descx, int *incx,
            const float *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    *dot = sdot_(n, x, incx, y, incy);
}

void pddot_(int *n, double *dot, const double *x, int *ix, int *jx, int *descx, int *incx,
            const double *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    *dot = ddot_(n, x, incx, y, incy);
}

void pcdotu_(int *n, float _Complex *dot, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    *dot = cdotu_(n, x, incx, y, incy);
}

void pzdotu_(int *n, double _Complex *dot, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    *dot = zdotu_(n, x, incx, y, incy);
}

void pcdotc_(int *n, float _Complex *dot, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    *dot = cdotc_(n, x, incx, y, incy);
}

void pzdotc_(int *n, double _Complex *dot, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    *dot = zdotc_(n, x, incx, y, incy);
}

/* NRM2 */
void psnrm2_(int *n, float *norm, const float *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *norm = snrm2_(n, x, incx);
}

void pdnrm2_(int *n, double *norm, const double *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *norm = dnrm2_(n, x, incx);
}

void pcnrm2_(int *n, float *norm, const float _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *norm = scnrm2_(n, x, incx);
}

void pznrm2_(int *n, double *norm, const double _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *norm = dznrm2_(n, x, incx);
}

/* ASUM */
void psasum_(int *n, float *asum, const float *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *asum = sasum_(n, x, incx);
}

void pdasum_(int *n, double *asum, const double *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *asum = dasum_(n, x, incx);
}

void pcasum_(int *n, float *asum, const float _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *asum = scasum_(n, x, incx);
}

void pzasum_(int *n, double *asum, const double _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *asum = dzasum_(n, x, incx);
}

/* AMAX */
void psamax_(int *n, float *amax, int *indx, const float *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *indx = isamax_(n, x, incx);
    if (*indx > 0 && *indx <= *n) {
        *amax = fabsf(x[(*indx - 1) * (*incx)]);
    } else {
        *amax = 0.0f;
    }
}

void pdamax_(int *n, double *amax, int *indx, const double *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *indx = idamax_(n, x, incx);
    if (*indx > 0 && *indx <= *n) {
        *amax = fabs(x[(*indx - 1) * (*incx)]);
    } else {
        *amax = 0.0;
    }
}

void pcamax_(int *n, float *amax, int *indx, const float _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *indx = icamax_(n, x, incx);
    if (*indx > 0 && *indx <= *n) {
        float _Complex val = x[(*indx - 1) * (*incx)];
        *amax = cabsf(val);
    } else {
        *amax = 0.0f;
    }
}

void pzamax_(int *n, double *amax, int *indx, const double _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *indx = izamax_(n, x, incx);
    if (*indx > 0 && *indx <= *n) {
        double _Complex val = x[(*indx - 1) * (*incx)];
        *amax = cabs(val);
    } else {
        *amax = 0.0;
    }
}

/* =========================================================================
 * PBLAS LEVEL 2 - Matrix-vector operations delegating to BLAS Level 2
 * ========================================================================= */

/* GEMV */
void psgemv_(const char *trans, int *m, int *n, float *alpha,
             const float *a, int *ia, int *ja, int *desca,
             const float *x, int *ix, int *jx, int *descx, int *incx,
             float *beta, float *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    int lda = *m;
    sgemv_(trans, m, n, alpha, a, &lda, x, incx, beta, y, incy);
}

void pdgemv_(const char *trans, int *m, int *n, double *alpha,
             const double *a, int *ia, int *ja, int *desca,
             const double *x, int *ix, int *jx, int *descx, int *incx,
             double *beta, double *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    int lda = *m;
    dgemv_(trans, m, n, alpha, a, &lda, x, incx, beta, y, incy);
}

void pcgemv_(const char *trans, int *m, int *n, float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *beta, float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    int lda = *m;
    cgemv_(trans, m, n, alpha, a, &lda, x, incx, beta, y, incy);
}

void pzgemv_(const char *trans, int *m, int *n, double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *beta, double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    int lda = *m;
    zgemv_(trans, m, n, alpha, a, &lda, x, incx, beta, y, incy);
}

/* SYMV / HEMV */
void pssymv_(const char *uplo, int *n, float *alpha,
             const float *a, int *ia, int *ja, int *desca,
             const float *x, int *ix, int *jx, int *descx, int *incx,
             float *beta, float *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    int lda = *n;
    ssymv_(uplo, n, alpha, a, &lda, x, incx, beta, y, incy);
}

void pdsymv_(const char *uplo, int *n, double *alpha,
             const double *a, int *ia, int *ja, int *desca,
             const double *x, int *ix, int *jx, int *descx, int *incx,
             double *beta, double *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    int lda = *n;
    dsymv_(uplo, n, alpha, a, &lda, x, incx, beta, y, incy);
}

void pchemv_(const char *uplo, int *n, float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *beta, float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    int lda = *n;
    chemv_(uplo, n, alpha, a, &lda, x, incx, beta, y, incy);
}

void pzhemv_(const char *uplo, int *n, double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *beta, double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    int lda = *n;
    zhemv_(uplo, n, alpha, a, &lda, x, incx, beta, y, incy);
}

/* TRMV */
void pstrmv_(const char *uplo, const char *trans, const char *diag, int *n,
             const float *a, int *ia, int *ja, int *desca,
             float *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    int lda = *n;
    strmv_(uplo, trans, diag, n, a, &lda, x, incx);
}

void pdtrmv_(const char *uplo, const char *trans, const char *diag, int *n,
             const double *a, int *ia, int *ja, int *desca,
             double *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    int lda = *n;
    dtrmv_(uplo, trans, diag, n, a, &lda, x, incx);
}

void pctrmv_(const char *uplo, const char *trans, const char *diag, int *n,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    int lda = *n;
    ctrmv_(uplo, trans, diag, n, a, &lda, x, incx);
}

void pztrmv_(const char *uplo, const char *trans, const char *diag, int *n,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    int lda = *n;
    ztrmv_(uplo, trans, diag, n, a, &lda, x, incx);
}

/* TRSV */
void pstrsv_(const char *uplo, const char *trans, const char *diag, int *n,
             const float *a, int *ia, int *ja, int *desca,
             float *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    int lda = *n;
    strsv_(uplo, trans, diag, n, a, &lda, x, incx);
}

void pdtrsv_(const char *uplo, const char *trans, const char *diag, int *n,
             const double *a, int *ia, int *ja, int *desca,
             double *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    int lda = *n;
    dtrsv_(uplo, trans, diag, n, a, &lda, x, incx);
}

void pctrsv_(const char *uplo, const char *trans, const char *diag, int *n,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    int lda = *n;
    ctrsv_(uplo, trans, diag, n, a, &lda, x, incx);
}

void pztrsv_(const char *uplo, const char *trans, const char *diag, int *n,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    int lda = *n;
    ztrsv_(uplo, trans, diag, n, a, &lda, x, incx);
}

/* GER / GERU / GERC */
void psger_(int *m, int *n, float *alpha,
            const float *x, int *ix, int *jx, int *descx, int *incx,
            const float *y, int *iy, int *jy, int *descy, int *incy,
            float *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    sger_(m, n, alpha, x, incx, y, incy, a, &lda);
}

void pdger_(int *m, int *n, double *alpha,
            const double *x, int *ix, int *jx, int *descx, int *incx,
            const double *y, int *iy, int *jy, int *descy, int *incy,
            double *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    dger_(m, n, alpha, x, incx, y, incy, a, &lda);
}

void pcgeru_(int *m, int *n, float _Complex *alpha,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
             float _Complex *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    cgeru_(m, n, alpha, x, incx, y, incy, a, &lda);
}

void pzgeru_(int *m, int *n, double _Complex *alpha,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
             double _Complex *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    zgeru_(m, n, alpha, x, incx, y, incy, a, &lda);
}

void pcgerc_(int *m, int *n, float _Complex *alpha,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
             float _Complex *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    cgerc_(m, n, alpha, x, incx, y, incy, a, &lda);
}

void pzgerc_(int *m, int *n, double _Complex *alpha,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
             double _Complex *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    zgerc_(m, n, alpha, x, incx, y, incy, a, &lda);
}

/* SYR / HER */
void pssyr_(const char *uplo, int *n, float *alpha,
            const float *x, int *ix, int *jx, int *descx, int *incx,
            float *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    ssyr_(uplo, n, alpha, x, incx, a, &lda);
}

void pdsyr_(const char *uplo, int *n, double *alpha,
            const double *x, int *ix, int *jx, int *descx, int *incx,
            double *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    dsyr_(uplo, n, alpha, x, incx, a, &lda);
}

void pcher_(const char *uplo, int *n, float *alpha,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            float _Complex *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    cher_(uplo, n, alpha, x, incx, a, &lda);
}

void pzher_(const char *uplo, int *n, double *alpha,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            double _Complex *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zher_(uplo, n, alpha, x, incx, a, &lda);
}

/* SYR2 / HER2 */
void pssyr2_(const char *uplo, int *n, float *alpha,
             const float *x, int *ix, int *jx, int *descx, int *incx,
             const float *y, int *iy, int *jy, int *descy, int *incy,
             float *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    ssyr2_(uplo, n, alpha, x, incx, y, incy, a, &lda);
}

void pdsyr2_(const char *uplo, int *n, double *alpha,
             const double *x, int *ix, int *jx, int *descx, int *incx,
             const double *y, int *iy, int *jy, int *descy, int *incy,
             double *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    dsyr2_(uplo, n, alpha, x, incx, y, incy, a, &lda);
}

void pcher2_(const char *uplo, int *n, float _Complex *alpha,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
             float _Complex *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    cher2_(uplo, n, alpha, x, incx, y, incy, a, &lda);
}

void pzher2_(const char *uplo, int *n, double _Complex *alpha,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
             double _Complex *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zher2_(uplo, n, alpha, x, incx, y, incy, a, &lda);
}

/* =========================================================================
 * PBLAS LEVEL 3 - Matrix-matrix operations delegating to BLAS Level 3
 * ========================================================================= */

/* GEMM */
void psgemm_(const char *transa, const char *transb, int *m, int *n, int *k,
             float *alpha, const float *a, int *ia, int *ja, int *desca,
             const float *b, int *ib, int *jb, int *descb,
             float *beta, float *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ic; (void)jc; (void)descc;
    int lda = (*transa == 'N' || *transa == 'n') ? *m : *k;
    int ldb = (*transb == 'N' || *transb == 'n') ? *k : *n;
    int ldc = *m;
    sgemm_(transa, transb, m, n, k, alpha, a, &lda, b, &ldb, beta, c, &ldc);
}

void pdgemm_(const char *transa, const char *transb, int *m, int *n, int *k,
             double *alpha, const double *a, int *ia, int *ja, int *desca,
             const double *b, int *ib, int *jb, int *descb,
             double *beta, double *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ic; (void)jc; (void)descc;
    int lda = (*transa == 'N' || *transa == 'n') ? *m : *k;
    int ldb = (*transb == 'N' || *transb == 'n') ? *k : *n;
    int ldc = *m;
    dgemm_(transa, transb, m, n, k, alpha, a, &lda, b, &ldb, beta, c, &ldc);
}

void pcgemm_(const char *transa, const char *transb, int *m, int *n, int *k,
             float _Complex *alpha, const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *beta, float _Complex *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ic; (void)jc; (void)descc;
    int lda = (*transa == 'N' || *transa == 'n') ? *m : *k;
    int ldb = (*transb == 'N' || *transb == 'n') ? *k : *n;
    int ldc = *m;
    cgemm_(transa, transb, m, n, k, alpha, a, &lda, b, &ldb, beta, c, &ldc);
}

void pzgemm_(const char *transa, const char *transb, int *m, int *n, int *k,
             double _Complex *alpha, const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *beta, double _Complex *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ic; (void)jc; (void)descc;
    int lda = (*transa == 'N' || *transa == 'n') ? *m : *k;
    int ldb = (*transb == 'N' || *transb == 'n') ? *k : *n;
    int ldc = *m;
    zgemm_(transa, transb, m, n, k, alpha, a, &lda, b, &ldb, beta, c, &ldc);
}

/* SYMM / HEMM */
void pssymm_(const char *side, const char *uplo, int *m, int *n,
             float *alpha, const float *a, int *ia, int *ja, int *desca,
             const float *b, int *ib, int *jb, int *descb,
             float *beta, float *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ic; (void)jc; (void)descc;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldb = *m;
    int ldc = *m;
    ssymm_(side, uplo, m, n, alpha, a, &lda, b, &ldb, beta, c, &ldc);
}

void pdsymm_(const char *side, const char *uplo, int *m, int *n,
             double *alpha, const double *a, int *ia, int *ja, int *desca,
             const double *b, int *ib, int *jb, int *descb,
             double *beta, double *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ic; (void)jc; (void)descc;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldb = *m;
    int ldc = *m;
    dsymm_(side, uplo, m, n, alpha, a, &lda, b, &ldb, beta, c, &ldc);
}

void pchemm_(const char *side, const char *uplo, int *m, int *n,
             float _Complex *alpha, const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *beta, float _Complex *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ic; (void)jc; (void)descc;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldb = *m;
    int ldc = *m;
    chemm_(side, uplo, m, n, alpha, a, &lda, b, &ldb, beta, c, &ldc);
}

void pzhemm_(const char *side, const char *uplo, int *m, int *n,
             double _Complex *alpha, const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *beta, double _Complex *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ic; (void)jc; (void)descc;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldb = *m;
    int ldc = *m;
    zhemm_(side, uplo, m, n, alpha, a, &lda, b, &ldb, beta, c, &ldc);
}

/* SYRK / HERK */
void pssyrk_(const char *uplo, const char *trans, int *n, int *k,
             float *alpha, const float *a, int *ia, int *ja, int *desca,
             float *beta, float *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ic; (void)jc; (void)descc;
    int lda = (*trans == 'N' || *trans == 'n') ? *n : *k;
    int ldc = *n;
    ssyrk_(uplo, trans, n, k, alpha, a, &lda, beta, c, &ldc);
}

void pdsyrk_(const char *uplo, const char *trans, int *n, int *k,
             double *alpha, const double *a, int *ia, int *ja, int *desca,
             double *beta, double *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ic; (void)jc; (void)descc;
    int lda = (*trans == 'N' || *trans == 'n') ? *n : *k;
    int ldc = *n;
    dsyrk_(uplo, trans, n, k, alpha, a, &lda, beta, c, &ldc);
}

void pcherk_(const char *uplo, const char *trans, int *n, int *k,
             float *alpha, const float _Complex *a, int *ia, int *ja, int *desca,
             float *beta, float _Complex *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ic; (void)jc; (void)descc;
    int lda = (*trans == 'N' || *trans == 'n') ? *n : *k;
    int ldc = *n;
    cherk_(uplo, trans, n, k, alpha, a, &lda, beta, c, &ldc);
}

void pzherk_(const char *uplo, const char *trans, int *n, int *k,
             double *alpha, const double _Complex *a, int *ia, int *ja, int *desca,
             double *beta, double _Complex *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ic; (void)jc; (void)descc;
    int lda = (*trans == 'N' || *trans == 'n') ? *n : *k;
    int ldc = *n;
    zherk_(uplo, trans, n, k, alpha, a, &lda, beta, c, &ldc);
}

/* SYR2K / HER2K */
void pssyr2k_(const char *uplo, const char *trans, int *n, int *k,
              float *alpha, const float *a, int *ia, int *ja, int *desca,
              const float *b, int *ib, int *jb, int *descb,
              float *beta, float *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ic; (void)jc; (void)descc;
    int lda = (*trans == 'N' || *trans == 'n') ? *n : *k;
    int ldb = (*trans == 'N' || *trans == 'n') ? *n : *k;
    int ldc = *n;
    ssyr2k_(uplo, trans, n, k, alpha, a, &lda, b, &ldb, beta, c, &ldc);
}

void pdsyr2k_(const char *uplo, const char *trans, int *n, int *k,
              double *alpha, const double *a, int *ia, int *ja, int *desca,
              const double *b, int *ib, int *jb, int *descb,
              double *beta, double *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ic; (void)jc; (void)descc;
    int lda = (*trans == 'N' || *trans == 'n') ? *n : *k;
    int ldb = (*trans == 'N' || *trans == 'n') ? *n : *k;
    int ldc = *n;
    dsyr2k_(uplo, trans, n, k, alpha, a, &lda, b, &ldb, beta, c, &ldc);
}

void pcher2k_(const char *uplo, const char *trans, int *n, int *k,
              float _Complex *alpha, const float _Complex *a, int *ia, int *ja, int *desca,
              const float _Complex *b, int *ib, int *jb, int *descb,
              float *beta, float _Complex *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ic; (void)jc; (void)descc;
    int lda = (*trans == 'N' || *trans == 'n') ? *n : *k;
    int ldb = (*trans == 'N' || *trans == 'n') ? *n : *k;
    int ldc = *n;
    cher2k_(uplo, trans, n, k, alpha, a, &lda, b, &ldb, beta, c, &ldc);
}

void pzher2k_(const char *uplo, const char *trans, int *n, int *k,
              double _Complex *alpha, const double _Complex *a, int *ia, int *ja, int *desca,
              const double _Complex *b, int *ib, int *jb, int *descb,
              double *beta, double _Complex *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ic; (void)jc; (void)descc;
    int lda = (*trans == 'N' || *trans == 'n') ? *n : *k;
    int ldb = (*trans == 'N' || *trans == 'n') ? *n : *k;
    int ldc = *n;
    zher2k_(uplo, trans, n, k, alpha, a, &lda, b, &ldb, beta, c, &ldc);
}

/* TRMM */
void pstrmm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, float *alpha,
             const float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldb = *m;
    strmm_(side, uplo, trans, diag, m, n, alpha, a, &lda, b, &ldb);
}

void pdtrmm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, double *alpha,
             const double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldb = *m;
    dtrmm_(side, uplo, trans, diag, m, n, alpha, a, &lda, b, &ldb);
}

void pctrmm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldb = *m;
    ctrmm_(side, uplo, trans, diag, m, n, alpha, a, &lda, b, &ldb);
}

void pztrmm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldb = *m;
    ztrmm_(side, uplo, trans, diag, m, n, alpha, a, &lda, b, &ldb);
}

/* TRSM */
void pstrsm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, float *alpha,
             const float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldb = *m;
    strsm_(side, uplo, trans, diag, m, n, alpha, a, &lda, b, &ldb);
}

void pdtrsm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, double *alpha,
             const double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldb = *m;
    dtrsm_(side, uplo, trans, diag, m, n, alpha, a, &lda, b, &ldb);
}

void pctrsm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldb = *m;
    ctrsm_(side, uplo, trans, diag, m, n, alpha, a, &lda, b, &ldb);
}

void pztrsm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldb = *m;
    ztrsm_(side, uplo, trans, diag, m, n, alpha, a, &lda, b, &ldb);
}

/* =========================================================================
 * ScaLAPACK DRIVERS - Delegate to LAPACK drivers
 * ========================================================================= */

/* Linear System Solvers - GESV */
void psgesv_(int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, int *ipiv,
             float *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    sgesv_(n, nrhs, a, &lda, ipiv, b, &ldb, info);
}

void pdgesv_(int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, int *ipiv,
             double *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    dgesv_(n, nrhs, a, &lda, ipiv, b, &ldb, info);
}

void pcgesv_(int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
             float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    cgesv_(n, nrhs, a, &lda, ipiv, b, &ldb, info);
}

void pzgesv_(int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
             double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    zgesv_(n, nrhs, a, &lda, ipiv, b, &ldb, info);
}

/* Positive Definite - POSV */
void psposv_(const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    sposv_(uplo, n, nrhs, a, &lda, b, &ldb, info);
}

void pdposv_(const char *uplo, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    dposv_(uplo, n, nrhs, a, &lda, b, &ldb, info);
}

void pcposv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    cposv_(uplo, n, nrhs, a, &lda, b, &ldb, info);
}

void pzposv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    zposv_(uplo, n, nrhs, a, &lda, b, &ldb, info);
}

/* Least Squares - GELS */
void psgels_(const char *trans, int *m, int *n, int *nrhs,
             float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb,
             float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    sgels_(trans, m, n, nrhs, a, &lda, b, &ldb, work, lwork, info);
}

void pdgels_(const char *trans, int *m, int *n, int *nrhs,
             double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb,
             double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    dgels_(trans, m, n, nrhs, a, &lda, b, &ldb, work, lwork, info);
}

void pcgels_(const char *trans, int *m, int *n, int *nrhs,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    cgels_(trans, m, n, nrhs, a, &lda, b, &ldb, work, lwork, info);
}

void pzgels_(const char *trans, int *m, int *n, int *nrhs,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    zgels_(trans, m, n, nrhs, a, &lda, b, &ldb, work, lwork, info);
}

/* Symmetric Eigenvalue - SYEV / HEEV */
void pssyev_(const char *jobz, const char *uplo, int *n,
             float *a, int *ia, int *ja, int *desca,
             float *w, float *z, int *iz, int *jz, int *descz,
             float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iz; (void)jz; (void)descz;
    int lda = *n;
    ssyev_(jobz, uplo, n, a, &lda, w, work, lwork, info);
    if (*jobz == 'V' || *jobz == 'v') {
        memcpy(z, a, (size_t)(*n) * (*n) * sizeof(float));
    }
}

void pdsyev_(const char *jobz, const char *uplo, int *n,
             double *a, int *ia, int *ja, int *desca,
             double *w, double *z, int *iz, int *jz, int *descz,
             double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iz; (void)jz; (void)descz;
    int lda = *n;
    dsyev_(jobz, uplo, n, a, &lda, w, work, lwork, info);
    if (*jobz == 'V' || *jobz == 'v') {
        memcpy(z, a, (size_t)(*n) * (*n) * sizeof(double));
    }
}

void pcheev_(const char *jobz, const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             float *w, float _Complex *z, int *iz, int *jz, int *descz,
             float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iz; (void)jz; (void)descz;
    (void)lrwork;
    int lda = *n;
    cheev_(jobz, uplo, n, a, &lda, w, work, lwork, rwork, info);
    if (*jobz == 'V' || *jobz == 'v') {
        memcpy(z, a, (size_t)(*n) * (*n) * sizeof(float _Complex));
    }
}

void pzheev_(const char *jobz, const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             double *w, double _Complex *z, int *iz, int *jz, int *descz,
             double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iz; (void)jz; (void)descz;
    (void)lrwork;
    int lda = *n;
    zheev_(jobz, uplo, n, a, &lda, w, work, lwork, rwork, info);
    if (*jobz == 'V' || *jobz == 'v') {
        memcpy(z, a, (size_t)(*n) * (*n) * sizeof(double _Complex));
    }
}

/* SVD - GESVD */
void psgesvd_(const char *jobu, const char *jobvt, int *m, int *n,
              float *a, int *ia, int *ja, int *desca,
              float *s, float *u, int *iu, int *ju, int *descu,
              float *vt, int *ivt, int *jvt, int *descvt,
              float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iu; (void)ju; (void)descu;
    (void)ivt; (void)jvt; (void)descvt;
    int lda = *m;
    int ldu = *m;
    int ldvt = (*n < *m) ? *n : *m;
    sgesvd_(jobu, jobvt, m, n, a, &lda, s, u, &ldu, vt, &ldvt, work, lwork, info);
}

void pdgesvd_(const char *jobu, const char *jobvt, int *m, int *n,
              double *a, int *ia, int *ja, int *desca,
              double *s, double *u, int *iu, int *ju, int *descu,
              double *vt, int *ivt, int *jvt, int *descvt,
              double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iu; (void)ju; (void)descu;
    (void)ivt; (void)jvt; (void)descvt;
    int lda = *m;
    int ldu = *m;
    int ldvt = (*n < *m) ? *n : *m;
    dgesvd_(jobu, jobvt, m, n, a, &lda, s, u, &ldu, vt, &ldvt, work, lwork, info);
}

void pcgesvd_(const char *jobu, const char *jobvt, int *m, int *n,
              float _Complex *a, int *ia, int *ja, int *desca,
              float *s, float _Complex *u, int *iu, int *ju, int *descu,
              float _Complex *vt, int *ivt, int *jvt, int *descvt,
              float _Complex *work, int *lwork, float *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iu; (void)ju; (void)descu;
    (void)ivt; (void)jvt; (void)descvt;
    int lda = *m;
    int ldu = *m;
    int ldvt = (*n < *m) ? *n : *m;
    cgesvd_(jobu, jobvt, m, n, a, &lda, s, u, &ldu, vt, &ldvt, work, lwork, rwork, info);
}

void pzgesvd_(const char *jobu, const char *jobvt, int *m, int *n,
              double _Complex *a, int *ia, int *ja, int *desca,
              double *s, double _Complex *u, int *iu, int *ju, int *descu,
              double _Complex *vt, int *ivt, int *jvt, int *descvt,
              double _Complex *work, int *lwork, double *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iu; (void)ju; (void)descu;
    (void)ivt; (void)jvt; (void)descvt;
    int lda = *m;
    int ldu = *m;
    int ldvt = (*n < *m) ? *n : *m;
    zgesvd_(jobu, jobvt, m, n, a, &lda, s, u, &ldu, vt, &ldvt, work, lwork, rwork, info);
}

/* =========================================================================
 * ScaLAPACK COMPUTATIONAL ROUTINES - Delegate to LAPACK computational
 * ========================================================================= */

/* LU Factorization - GETRF */
void psgetrf_(int *m, int *n, float *a, int *ia, int *ja, int *desca, int *ipiv, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    sgetrf_(m, n, a, &lda, ipiv, info);
}

void pdgetrf_(int *m, int *n, double *a, int *ia, int *ja, int *desca, int *ipiv, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    dgetrf_(m, n, a, &lda, ipiv, info);
}

void pcgetrf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    cgetrf_(m, n, a, &lda, ipiv, info);
}

void pzgetrf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    zgetrf_(m, n, a, &lda, ipiv, info);
}

/* Cholesky Factorization - POTRF */
void pspotrf_(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    spotrf_(uplo, n, a, &lda, info);
}

void pdpotrf_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    dpotrf_(uplo, n, a, &lda, info);
}

void pcpotrf_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    cpotrf_(uplo, n, a, &lda, info);
}

void pzpotrf_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zpotrf_(uplo, n, a, &lda, info);
}

/* QR Factorization - GEQRF */
void psgeqrf_(int *m, int *n, float *a, int *ia, int *ja, int *desca,
              float *tau, float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    sgeqrf_(m, n, a, &lda, tau, work, lwork, info);
}

void pdgeqrf_(int *m, int *n, double *a, int *ia, int *ja, int *desca,
              double *tau, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    dgeqrf_(m, n, a, &lda, tau, work, lwork, info);
}

void pcgeqrf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    cgeqrf_(m, n, a, &lda, tau, work, lwork, info);
}

void pzgeqrf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    zgeqrf_(m, n, a, &lda, tau, work, lwork, info);
}

/* Solve using LU - GETRS */
void psgetrs_(const char *trans, int *n, int *nrhs,
              const float *a, int *ia, int *ja, int *desca, int *ipiv,
              float *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    sgetrs_(trans, n, nrhs, a, &lda, ipiv, b, &ldb, info);
}

void pdgetrs_(const char *trans, int *n, int *nrhs,
              const double *a, int *ia, int *ja, int *desca, int *ipiv,
              double *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    dgetrs_(trans, n, nrhs, a, &lda, ipiv, b, &ldb, info);
}

void pcgetrs_(const char *trans, int *n, int *nrhs,
              const float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
              float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    cgetrs_(trans, n, nrhs, a, &lda, ipiv, b, &ldb, info);
}

void pzgetrs_(const char *trans, int *n, int *nrhs,
              const double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
              double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    zgetrs_(trans, n, nrhs, a, &lda, ipiv, b, &ldb, info);
}

/* Solve using Cholesky - POTRS */
void pspotrs_(const char *uplo, int *n, int *nrhs,
              const float *a, int *ia, int *ja, int *desca,
              float *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    spotrs_(uplo, n, nrhs, a, &lda, b, &ldb, info);
}

void pdpotrs_(const char *uplo, int *n, int *nrhs,
              const double *a, int *ia, int *ja, int *desca,
              double *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    dpotrs_(uplo, n, nrhs, a, &lda, b, &ldb, info);
}

void pcpotrs_(const char *uplo, int *n, int *nrhs,
              const float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    cpotrs_(uplo, n, nrhs, a, &lda, b, &ldb, info);
}

void pzpotrs_(const char *uplo, int *n, int *nrhs,
              const double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    zpotrs_(uplo, n, nrhs, a, &lda, b, &ldb, info);
}

/* Matrix Inversion - GETRI */
void psgetri_(int *n, float *a, int *ia, int *ja, int *desca, int *ipiv,
              float *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iwork; (void)liwork;
    int lda = *n;
    sgetri_(n, a, &lda, ipiv, work, lwork, info);
}

void pdgetri_(int *n, double *a, int *ia, int *ja, int *desca, int *ipiv,
              double *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iwork; (void)liwork;
    int lda = *n;
    dgetri_(n, a, &lda, ipiv, work, lwork, info);
}

void pcgetri_(int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
              float _Complex *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iwork; (void)liwork;
    int lda = *n;
    cgetri_(n, a, &lda, ipiv, work, lwork, info);
}

void pzgetri_(int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
              double _Complex *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iwork; (void)liwork;
    int lda = *n;
    zgetri_(n, a, &lda, ipiv, work, lwork, info);
}

/* Generate Q from QR - ORGQR / UNGQR */
void psorgqr_(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca,
              const float *tau, float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    sorgqr_(m, n, k, a, &lda, tau, work, lwork, info);
}

void pdorgqr_(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca,
              const double *tau, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    dorgqr_(m, n, k, a, &lda, tau, work, lwork, info);
}

void pcungqr_(int *m, int *n, int *k, float _Complex *a, int *ia, int *ja, int *desca,
              const float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    cungqr_(m, n, k, a, &lda, tau, work, lwork, info);
}

void pzungqr_(int *m, int *n, int *k, double _Complex *a, int *ia, int *ja, int *desca,
              const double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    zungqr_(m, n, k, a, &lda, tau, work, lwork, info);
}

/* Reduction to Tridiagonal - SYTRD / HETRD */
void pssytrd_(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca,
              float *d, float *e, float *tau,
              float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    ssytrd_(uplo, n, a, &lda, d, e, tau, work, lwork, info);
}

void pdsytrd_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca,
              double *d, double *e, double *tau,
              double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    dsytrd_(uplo, n, a, &lda, d, e, tau, work, lwork, info);
}

void pchetrd_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca,
              float *d, float *e, float _Complex *tau,
              float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    chetrd_(uplo, n, a, &lda, d, e, tau, work, lwork, info);
}

void pzhetrd_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca,
              double *d, double *e, double _Complex *tau,
              double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zhetrd_(uplo, n, a, &lda, d, e, tau, work, lwork, info);
}

/* =========================================================================
 * ScaLAPACK AUXILIARY ROUTINES - Delegate to LAPACK auxiliary
 * ========================================================================= */

/* Matrix Equilibration - GEEQU */
void psgeequ_(int *m, int *n, const float *a, int *ia, int *ja, int *desca,
              float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    sgeequ_(m, n, a, &lda, r, c, rowcnd, colcnd, amax, info);
}

void pdgeequ_(int *m, int *n, const double *a, int *ia, int *ja, int *desca,
              double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    dgeequ_(m, n, a, &lda, r, c, rowcnd, colcnd, amax, info);
}

void pcgeequ_(int *m, int *n, const float _Complex *a, int *ia, int *ja, int *desca,
              float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    cgeequ_(m, n, a, &lda, r, c, rowcnd, colcnd, amax, info);
}

void pzgeequ_(int *m, int *n, const double _Complex *a, int *ia, int *ja, int *desca,
              double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    zgeequ_(m, n, a, &lda, r, c, rowcnd, colcnd, amax, info);
}

/* Condition Number Estimation - GECON */
void psgecon_(const char *norm, int *n, const float *a, int *ia, int *ja, int *desca,
              float *anorm, float *rcond, float *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork; (void)liwork;
    int lda = *n;
    sgecon_(norm, n, a, &lda, anorm, rcond, work, iwork, info);
}

void pdgecon_(const char *norm, int *n, const double *a, int *ia, int *ja, int *desca,
              double *anorm, double *rcond, double *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork; (void)liwork;
    int lda = *n;
    dgecon_(norm, n, a, &lda, anorm, rcond, work, iwork, info);
}

void pcgecon_(const char *norm, int *n, const float _Complex *a, int *ia, int *ja, int *desca,
              float *anorm, float *rcond, float _Complex *work, int *lwork, float *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork;
    int lda = *n;
    cgecon_(norm, n, a, &lda, anorm, rcond, work, rwork, info);
}

void pzgecon_(const char *norm, int *n, const double _Complex *a, int *ia, int *ja, int *desca,
              double *anorm, double *rcond, double _Complex *work, int *lwork, double *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork;
    int lda = *n;
    zgecon_(norm, n, a, &lda, anorm, rcond, work, rwork, info);
}

/* Iterative Refinement - GERFS */
void psgerfs_(const char *trans, int *n, int *nrhs,
              const float *a, int *ia, int *ja, int *desca,
              const float *af, int *iaf, int *jaf, int *descaf, int *ipiv,
              const float *b, int *ib, int *jb, int *descb,
              float *x, int *ix, int *jx, int *descx,
              float *ferr, float *berr,
              float *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)liwork;
    int lda = *n;
    int ldaf = *n;
    int ldb = *n;
    int ldx = *n;
    sgerfs_(trans, n, nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, info);
}

void pdgerfs_(const char *trans, int *n, int *nrhs,
              const double *a, int *ia, int *ja, int *desca,
              const double *af, int *iaf, int *jaf, int *descaf, int *ipiv,
              const double *b, int *ib, int *jb, int *descb,
              double *x, int *ix, int *jx, int *descx,
              double *ferr, double *berr,
              double *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)liwork;
    int lda = *n;
    int ldaf = *n;
    int ldb = *n;
    int ldx = *n;
    dgerfs_(trans, n, nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, iwork, info);
}

void pcgerfs_(const char *trans, int *n, int *nrhs,
              const float _Complex *a, int *ia, int *ja, int *desca,
              const float _Complex *af, int *iaf, int *jaf, int *descaf, int *ipiv,
              const float _Complex *b, int *ib, int *jb, int *descb,
              float _Complex *x, int *ix, int *jx, int *descx,
              float *ferr, float *berr,
              float _Complex *work, int *lwork, float *rwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)liwork;
    int lda = *n;
    int ldaf = *n;
    int ldb = *n;
    int ldx = *n;
    cgerfs_(trans, n, nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, iwork, info);
}

void pzgerfs_(const char *trans, int *n, int *nrhs,
              const double _Complex *a, int *ia, int *ja, int *desca,
              const double _Complex *af, int *iaf, int *jaf, int *descaf, int *ipiv,
              const double _Complex *b, int *ib, int *jb, int *descb,
              double _Complex *x, int *ix, int *jx, int *descx,
              double *ferr, double *berr,
              double _Complex *work, int *lwork, double *rwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)liwork;
    int lda = *n;
    int ldaf = *n;
    int ldb = *n;
    int ldx = *n;
    zgerfs_(trans, n, nrhs, a, &lda, af, &ldaf, ipiv, b, &ldb, x, &ldx, ferr, berr, work, rwork, iwork, info);
}

/* =========================================================================
 * BATCH 7: PBLAS Complex Symmetric Level 2/3 + dot/ger additions
 * ========================================================================= */

/* PCDOT / PZDOT — complex dot product (conjugate form) */
void pcdot_(int *n, float _Complex *dot,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    /* Use conjugate dot product as the default complex dot */
    extern float _Complex cdotc_(const int *, const float _Complex *, const int *,
                                  const float _Complex *, const int *);
    *dot = cdotc_(n, x, incx, y, incy);
}
void pcdot(int *n, float _Complex *dot,
           const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
           const float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    pcdot_(n, dot, x, ix, jx, descx, incx, y, iy, jy, descy, incy);
}

void pzdot_(int *n, double _Complex *dot,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    extern double _Complex zdotc_(const int *, const double _Complex *, const int *,
                                   const double _Complex *, const int *);
    *dot = zdotc_(n, x, incx, y, incy);
}
void pzdot(int *n, double _Complex *dot,
           const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
           const double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    pzdot_(n, dot, x, ix, jx, descx, incx, y, iy, jy, descy, incy);
}

/* PCGER / PZGER — complex rank-1 update (unconjugated) */
void pcger_(int *m, int *n, float _Complex *alpha,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
            float _Complex *a, int *ia, int *ja, int *desca) {
    pcgeru_(m, n, alpha, x, ix, jx, descx, incx, y, iy, jy, descy, incy, a, ia, ja, desca);
}
void pcger(int *m, int *n, float _Complex *alpha,
           const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
           const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
           float _Complex *a, int *ia, int *ja, int *desca) {
    pcger_(m, n, alpha, x, ix, jx, descx, incx, y, iy, jy, descy, incy, a, ia, ja, desca);
}

void pzger_(int *m, int *n, double _Complex *alpha,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
            double _Complex *a, int *ia, int *ja, int *desca) {
    pzgeru_(m, n, alpha, x, ix, jx, descx, incx, y, iy, jy, descy, incy, a, ia, ja, desca);
}
void pzger(int *m, int *n, double _Complex *alpha,
           const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
           const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
           double _Complex *a, int *ia, int *ja, int *desca) {
    pzger_(m, n, alpha, x, ix, jx, descx, incx, y, iy, jy, descy, incy, a, ia, ja, desca);
}

/* PCSYMM / PZSYMM — complex symmetric matrix multiply */
void pcsymm_(const char *side, const char *uplo, int *m, int *n,
             float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *beta,
             float _Complex *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ic; (void)jc; (void)descc;
    int lda = ((*side == 'L' || *side == 'l') ? *m : *n);
    int ldb = *m;
    int ldc = *m;
    csymm_(side, uplo, m, n, alpha, a, &lda, b, &ldb, beta, c, &ldc);
}
void pcsymm(const char *side, const char *uplo, int *m, int *n,
            float _Complex *alpha,
            const float _Complex *a, int *ia, int *ja, int *desca,
            const float _Complex *b, int *ib, int *jb, int *descb,
            float _Complex *beta,
            float _Complex *c, int *ic, int *jc, int *descc) {
    pcsymm_(side, uplo, m, n, alpha, a, ia, ja, desca, b, ib, jb, descb, beta, c, ic, jc, descc);
}

void pzsymm_(const char *side, const char *uplo, int *m, int *n,
             double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *beta,
             double _Complex *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ic; (void)jc; (void)descc;
    int lda = ((*side == 'L' || *side == 'l') ? *m : *n);
    int ldb = *m;
    int ldc = *m;
    zsymm_(side, uplo, m, n, alpha, a, &lda, b, &ldb, beta, c, &ldc);
}
void pzsymm(const char *side, const char *uplo, int *m, int *n,
            double _Complex *alpha,
            const double _Complex *a, int *ia, int *ja, int *desca,
            const double _Complex *b, int *ib, int *jb, int *descb,
            double _Complex *beta,
            double _Complex *c, int *ic, int *jc, int *descc) {
    pzsymm_(side, uplo, m, n, alpha, a, ia, ja, desca, b, ib, jb, descb, beta, c, ic, jc, descc);
}

/* PCSYMV / PZSYMV — complex symmetric matrix-vector multiply */
void pcsymv_(const char *uplo, int *n, float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *beta,
             float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    int lda = *n;
    csymv_(uplo, n, alpha, a, &lda, x, incx, beta, y, incy);
}
void pcsymv(const char *uplo, int *n, float _Complex *alpha,
            const float _Complex *a, int *ia, int *ja, int *desca,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            float _Complex *beta,
            float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    pcsymv_(uplo, n, alpha, a, ia, ja, desca, x, ix, jx, descx, incx, beta, y, iy, jy, descy, incy);
}

void pzsymv_(const char *uplo, int *n, double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *beta,
             double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    int lda = *n;
    zsymv_(uplo, n, alpha, a, &lda, x, incx, beta, y, incy);
}
void pzsymv(const char *uplo, int *n, double _Complex *alpha,
            const double _Complex *a, int *ia, int *ja, int *desca,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            double _Complex *beta,
            double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    pzsymv_(uplo, n, alpha, a, ia, ja, desca, x, ix, jx, descx, incx, beta, y, iy, jy, descy, incy);
}

/* PCSYR / PZSYR — complex symmetric rank-1 update */
void pcsyr_(const char *uplo, int *n, float _Complex *alpha,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            float _Complex *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    csyr_(uplo, n, alpha, x, incx, a, &lda);
}
void pcsyr(const char *uplo, int *n, float _Complex *alpha,
           const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
           float _Complex *a, int *ia, int *ja, int *desca) {
    pcsyr_(uplo, n, alpha, x, ix, jx, descx, incx, a, ia, ja, desca);
}

void pzsyr_(const char *uplo, int *n, double _Complex *alpha,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            double _Complex *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zsyr_(uplo, n, alpha, x, incx, a, &lda);
}
void pzsyr(const char *uplo, int *n, double _Complex *alpha,
           const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
           double _Complex *a, int *ia, int *ja, int *desca) {
    pzsyr_(uplo, n, alpha, x, ix, jx, descx, incx, a, ia, ja, desca);
}

/* PCSYR2 / PZSYR2 — complex symmetric rank-2 update */
void pcsyr2_(const char *uplo, int *n, float _Complex *alpha,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
             float _Complex *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    csyr2_(uplo, n, alpha, x, incx, y, incy, a, &lda);
}
void pcsyr2(const char *uplo, int *n, float _Complex *alpha,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
            float _Complex *a, int *ia, int *ja, int *desca) {
    pcsyr2_(uplo, n, alpha, x, ix, jx, descx, incx, y, iy, jy, descy, incy, a, ia, ja, desca);
}

void pzsyr2_(const char *uplo, int *n, double _Complex *alpha,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
             double _Complex *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zsyr2_(uplo, n, alpha, x, incx, y, incy, a, &lda);
}
void pzsyr2(const char *uplo, int *n, double _Complex *alpha,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
            double _Complex *a, int *ia, int *ja, int *desca) {
    pzsyr2_(uplo, n, alpha, x, ix, jx, descx, incx, y, iy, jy, descy, incy, a, ia, ja, desca);
}

/* PCSYRK / PZSYRK — complex symmetric rank-k update */
void pcsyrk_(const char *uplo, const char *trans, int *n, int *k,
             float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *beta,
             float _Complex *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ic; (void)jc; (void)descc;
    int lda = ((*trans == 'N' || *trans == 'n') ? *n : *k);
    int ldc = *n;
    csyrk_(uplo, trans, n, k, alpha, a, &lda, beta, c, &ldc);
}
void pcsyrk(const char *uplo, const char *trans, int *n, int *k,
            float _Complex *alpha,
            const float _Complex *a, int *ia, int *ja, int *desca,
            float _Complex *beta,
            float _Complex *c, int *ic, int *jc, int *descc) {
    pcsyrk_(uplo, trans, n, k, alpha, a, ia, ja, desca, beta, c, ic, jc, descc);
}

void pzsyrk_(const char *uplo, const char *trans, int *n, int *k,
             double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *beta,
             double _Complex *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ic; (void)jc; (void)descc;
    int lda = ((*trans == 'N' || *trans == 'n') ? *n : *k);
    int ldc = *n;
    zsyrk_(uplo, trans, n, k, alpha, a, &lda, beta, c, &ldc);
}
void pzsyrk(const char *uplo, const char *trans, int *n, int *k,
            double _Complex *alpha,
            const double _Complex *a, int *ia, int *ja, int *desca,
            double _Complex *beta,
            double _Complex *c, int *ic, int *jc, int *descc) {
    pzsyrk_(uplo, trans, n, k, alpha, a, ia, ja, desca, beta, c, ic, jc, descc);
}

/* PCSYR2K / PZSYR2K — complex symmetric rank-2k update */
void pcsyr2k_(const char *uplo, const char *trans, int *n, int *k,
              float _Complex *alpha,
              const float _Complex *a, int *ia, int *ja, int *desca,
              const float _Complex *b, int *ib, int *jb, int *descb,
              float _Complex *beta,
              float _Complex *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ic; (void)jc; (void)descc;
    int lda = ((*trans == 'N' || *trans == 'n') ? *n : *k);
    int ldb = lda;
    int ldc = *n;
    csyr2k_(uplo, trans, n, k, alpha, a, &lda, b, &ldb, beta, c, &ldc);
}
void pcsyr2k(const char *uplo, const char *trans, int *n, int *k,
             float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *beta,
             float _Complex *c, int *ic, int *jc, int *descc) {
    pcsyr2k_(uplo, trans, n, k, alpha, a, ia, ja, desca, b, ib, jb, descb, beta, c, ic, jc, descc);
}

void pzsyr2k_(const char *uplo, const char *trans, int *n, int *k,
              double _Complex *alpha,
              const double _Complex *a, int *ia, int *ja, int *desca,
              const double _Complex *b, int *ib, int *jb, int *descb,
              double _Complex *beta,
              double _Complex *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ic; (void)jc; (void)descc;
    int lda = ((*trans == 'N' || *trans == 'n') ? *n : *k);
    int ldb = lda;
    int ldc = *n;
    zsyr2k_(uplo, trans, n, k, alpha, a, &lda, b, &ldb, beta, c, &ldc);
}
void pzsyr2k(const char *uplo, const char *trans, int *n, int *k,
             double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *beta,
             double _Complex *c, int *ic, int *jc, int *descc) {
    pzsyr2k_(uplo, trans, n, k, alpha, a, ia, ja, desca, b, ib, jb, descb, beta, c, ic, jc, descc);
}
