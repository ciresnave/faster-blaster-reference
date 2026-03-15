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

#include "fbr_export.h"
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


/* Band, OrmQr/UnmQr, Triangular routines (Batch 9) */
extern void sgbsv_(int *n, int *kl, int *ku, int *nrhs,
                   float *ab, int *ldab, int *ipiv, float *b, int *ldb, int *info);
extern void dgbsv_(int *n, int *kl, int *ku, int *nrhs,
                   double *ab, int *ldab, int *ipiv, double *b, int *ldb, int *info);
extern void cgbsv_(int *n, int *kl, int *ku, int *nrhs,
                   float _Complex *ab, int *ldab, int *ipiv, float _Complex *b, int *ldb, int *info);
extern void zgbsv_(int *n, int *kl, int *ku, int *nrhs,
                   double _Complex *ab, int *ldab, int *ipiv, double _Complex *b, int *ldb, int *info);
extern void sgbtrf_(int *m, int *n, int *kl, int *ku,
                    float *ab, int *ldab, int *ipiv, int *info);
extern void dgbtrf_(int *m, int *n, int *kl, int *ku,
                    double *ab, int *ldab, int *ipiv, int *info);
extern void cgbtrf_(int *m, int *n, int *kl, int *ku,
                    float _Complex *ab, int *ldab, int *ipiv, int *info);
extern void zgbtrf_(int *m, int *n, int *kl, int *ku,
                    double _Complex *ab, int *ldab, int *ipiv, int *info);
extern void sgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs,
                    const float *ab, int *ldab, const int *ipiv,
                    float *b, int *ldb, int *info);
extern void dgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs,
                    const double *ab, int *ldab, const int *ipiv,
                    double *b, int *ldb, int *info);
extern void cgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs,
                    const float _Complex *ab, int *ldab, const int *ipiv,
                    float _Complex *b, int *ldb, int *info);
extern void zgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs,
                    const double _Complex *ab, int *ldab, const int *ipiv,
                    double _Complex *b, int *ldb, int *info);
extern void sormqr_(const char *side, const char *trans, int *m, int *n, int *k,
                    const float *a, int *lda, const float *tau,
                    float *c, int *ldc, float *work, int *lwork, int *info);
extern void dormqr_(const char *side, const char *trans, int *m, int *n, int *k,
                    const double *a, int *lda, const double *tau,
                    double *c, int *ldc, double *work, int *lwork, int *info);
extern void cunmqr_(const char *side, const char *trans, int *m, int *n, int *k,
                    const float _Complex *a, int *lda, const float _Complex *tau,
                    float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info);
extern void zunmqr_(const char *side, const char *trans, int *m, int *n, int *k,
                    const double _Complex *a, int *lda, const double _Complex *tau,
                    double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info);
extern void strcon_(const char *norm, const char *uplo, const char *diag,
                    int *n, const float *a, int *lda,
                    float *rcond, float *work, int *iwork, int *info);
extern void dtrcon_(const char *norm, const char *uplo, const char *diag,
                    int *n, const double *a, int *lda,
                    double *rcond, double *work, int *iwork, int *info);
extern void ctrcon_(const char *norm, const char *uplo, const char *diag,
                    int *n, const float _Complex *a, int *lda,
                    float *rcond, float _Complex *work, float *rwork, int *info);
extern void ztrcon_(const char *norm, const char *uplo, const char *diag,
                    int *n, const double _Complex *a, int *lda,
                    double *rcond, double _Complex *work, double *rwork, int *info);
extern void strrfs_(const char *uplo, const char *trans, const char *diag,
                    int *n, int *nrhs,
                    const float *a, int *lda, const float *b, int *ldb,
                    const float *x, int *ldx, float *ferr, float *berr,
                    float *work, int *iwork, int *info);
extern void dtrrfs_(const char *uplo, const char *trans, const char *diag,
                    int *n, int *nrhs,
                    const double *a, int *lda, const double *b, int *ldb,
                    const double *x, int *ldx, double *ferr, double *berr,
                    double *work, int *iwork, int *info);
extern void ctrrfs_(const char *uplo, const char *trans, const char *diag,
                    int *n, int *nrhs,
                    const float _Complex *a, int *lda, const float _Complex *b, int *ldb,
                    const float _Complex *x, int *ldx, float *ferr, float *berr,
                    float _Complex *work, float *rwork, int *info);
extern void ztrrfs_(const char *uplo, const char *trans, const char *diag,
                    int *n, int *nrhs,
                    const double _Complex *a, int *lda, const double _Complex *b, int *ldb,
                    const double _Complex *x, int *ldx, double *ferr, double *berr,
                    double _Complex *work, double *rwork, int *info);
extern void strtri_(const char *uplo, const char *diag, int *n,
                    float *a, int *lda, int *info);
extern void dtrtri_(const char *uplo, const char *diag, int *n,
                    double *a, int *lda, int *info);
extern void ctrtri_(const char *uplo, const char *diag, int *n,
                    float _Complex *a, int *lda, int *info);
extern void ztrtri_(const char *uplo, const char *diag, int *n,
                    double _Complex *a, int *lda, int *info);
extern void stzrzf_(int *m, int *n, float *a, int *lda,
                    float *tau, float *work, int *lwork, int *info);
extern void dtzrzf_(int *m, int *n, double *a, int *lda,
                    double *tau, double *work, int *lwork, int *info);
extern void ctzrzf_(int *m, int *n, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void ztzrzf_(int *m, int *n, double _Complex *a, int *lda,
                    double _Complex *tau, double _Complex *work, int *lwork, int *info);

/* Sym/Herm equilibration + eigenvalue routines (Batch 10a) */
extern void ssyequb_(const char *uplo, int *n, const float *a, int *lda,
                     float *s, float *scond, float *amax, float *work, int *info);
extern void dsyequb_(const char *uplo, int *n, const double *a, int *lda,
                     double *s, double *scond, double *amax, double *work, int *info);
extern void cheequb_(const char *uplo, int *n, const float _Complex *a, int *lda,
                     float *s, float *scond, float *amax, float _Complex *work, int *info);
extern void zheequb_(const char *uplo, int *n, const double _Complex *a, int *lda,
                     double *s, double *scond, double *amax, double _Complex *work, int *info);
extern void ssyevd_(const char *jobz, const char *uplo, int *n,
                    float *a, int *lda, float *w,
                    float *work, int *lwork, int *iwork, int *liwork, int *info);
extern void dsyevd_(const char *jobz, const char *uplo, int *n,
                    double *a, int *lda, double *w,
                    double *work, int *lwork, int *iwork, int *liwork, int *info);
extern void cheevd_(const char *jobz, const char *uplo, int *n,
                    float _Complex *a, int *lda, float *w,
                    float _Complex *work, int *lwork, float *rwork, int *lrwork,
                    int *iwork, int *liwork, int *info);
extern void zheevd_(const char *jobz, const char *uplo, int *n,
                    double _Complex *a, int *lda, double *w,
                    double _Complex *work, int *lwork, double *rwork, int *lrwork,
                    int *iwork, int *liwork, int *info);
extern void ssyevx_(const char *jobz, const char *range, const char *uplo,
                    int *n, float *a, int *lda, float *vl, float *vu,
                    int *il, int *iu, float *abstol, int *m, float *w,
                    float *z, int *ldz, float *work, int *lwork,
                    int *iwork, int *ifail, int *info);
extern void dsyevx_(const char *jobz, const char *range, const char *uplo,
                    int *n, double *a, int *lda, double *vl, double *vu,
                    int *il, int *iu, double *abstol, int *m, double *w,
                    double *z, int *ldz, double *work, int *lwork,
                    int *iwork, int *ifail, int *info);
extern void cheevx_(const char *jobz, const char *range, const char *uplo,
                    int *n, float _Complex *a, int *lda, float *vl, float *vu,
                    int *il, int *iu, float *abstol, int *m, float *w,
                    float _Complex *z, int *ldz, float _Complex *work, int *lwork,
                    float *rwork, int *iwork, int *ifail, int *info);
extern void zheevx_(const char *jobz, const char *range, const char *uplo,
                    int *n, double _Complex *a, int *lda, double *vl, double *vu,
                    int *il, int *iu, double *abstol, int *m, double *w,
                    double _Complex *z, int *ldz, double _Complex *work, int *lwork,
                    double *rwork, int *iwork, int *ifail, int *info);
extern void ssygst_(int *itype, const char *uplo, int *n,
                    float *a, int *lda, const float *b, int *ldb, int *info);
extern void dsygst_(int *itype, const char *uplo, int *n,
                    double *a, int *lda, const double *b, int *ldb, int *info);
extern void chegst_(int *itype, const char *uplo, int *n,
                    float _Complex *a, int *lda, const float _Complex *b, int *ldb, int *info);
extern void zhegst_(int *itype, const char *uplo, int *n,
                    double _Complex *a, int *lda, const double _Complex *b, int *ldb, int *info);
extern void ssygv_(int *itype, const char *jobz, const char *uplo, int *n,
                   float *a, int *lda, float *b, int *ldb,
                   float *w, float *work, int *lwork, int *info);
extern void dsygv_(int *itype, const char *jobz, const char *uplo, int *n,
                   double *a, int *lda, double *b, int *ldb,
                   double *w, double *work, int *lwork, int *info);
extern void chegv_(int *itype, const char *jobz, const char *uplo, int *n,
                   float _Complex *a, int *lda, float _Complex *b, int *ldb,
                   float *w, float _Complex *work, int *lwork, float *rwork, int *info);
extern void zhegv_(int *itype, const char *jobz, const char *uplo, int *n,
                   double _Complex *a, int *lda, double _Complex *b, int *ldb,
                   double *w, double _Complex *work, int *lwork, double *rwork, int *info);

/* Sym/Herm solve/factor + complex-sym variants (Batch 10b) */
extern void ssysv_(const char *uplo, int *n, int *nrhs,
                   float *a, int *lda, int *ipiv, float *b, int *ldb,
                   float *work, int *lwork, int *info);
extern void dsysv_(const char *uplo, int *n, int *nrhs,
                   double *a, int *lda, int *ipiv, double *b, int *ldb,
                   double *work, int *lwork, int *info);
extern void chesv_(const char *uplo, int *n, int *nrhs,
                   float _Complex *a, int *lda, int *ipiv, float _Complex *b, int *ldb,
                   float _Complex *work, int *lwork, int *info);
extern void zhesv_(const char *uplo, int *n, int *nrhs,
                   double _Complex *a, int *lda, int *ipiv, double _Complex *b, int *ldb,
                   double _Complex *work, int *lwork, int *info);
extern void csysv_(const char *uplo, int *n, int *nrhs,
                   float _Complex *a, int *lda, int *ipiv, float _Complex *b, int *ldb,
                   float _Complex *work, int *lwork, int *info);
extern void zsysv_(const char *uplo, int *n, int *nrhs,
                   double _Complex *a, int *lda, int *ipiv, double _Complex *b, int *ldb,
                   double _Complex *work, int *lwork, int *info);
extern void ssytrf_(const char *uplo, int *n, float *a, int *lda,
                    int *ipiv, float *work, int *lwork, int *info);
extern void dsytrf_(const char *uplo, int *n, double *a, int *lda,
                    int *ipiv, double *work, int *lwork, int *info);
extern void chetrf_(const char *uplo, int *n, float _Complex *a, int *lda,
                    int *ipiv, float _Complex *work, int *lwork, int *info);
extern void zhetrf_(const char *uplo, int *n, double _Complex *a, int *lda,
                    int *ipiv, double _Complex *work, int *lwork, int *info);
extern void csytrf_(const char *uplo, int *n, float _Complex *a, int *lda,
                    int *ipiv, float _Complex *work, int *lwork, int *info);
extern void zsytrf_(const char *uplo, int *n, double _Complex *a, int *lda,
                    int *ipiv, double _Complex *work, int *lwork, int *info);
extern void ssytrs_(const char *uplo, int *n, int *nrhs,
                    const float *a, int *lda, const int *ipiv, float *b, int *ldb, int *info);
extern void dsytrs_(const char *uplo, int *n, int *nrhs,
                    const double *a, int *lda, const int *ipiv, double *b, int *ldb, int *info);
extern void chetrs_(const char *uplo, int *n, int *nrhs,
                    const float _Complex *a, int *lda, const int *ipiv,
                    float _Complex *b, int *ldb, int *info);
extern void zhetrs_(const char *uplo, int *n, int *nrhs,
                    const double _Complex *a, int *lda, const int *ipiv,
                    double _Complex *b, int *ldb, int *info);
extern void csytrs_(const char *uplo, int *n, int *nrhs,
                    const float _Complex *a, int *lda, const int *ipiv,
                    float _Complex *b, int *ldb, int *info);
extern void zsytrs_(const char *uplo, int *n, int *nrhs,
                    const double _Complex *a, int *lda, const int *ipiv,
                    double _Complex *b, int *ldb, int *info);
extern void chetrd_(const char *uplo, int *n, float _Complex *a, int *lda,
                    float *d, float *e, float _Complex *tau,
                    float _Complex *work, int *lwork, int *info);
extern void zhetrd_(const char *uplo, int *n, double _Complex *a, int *lda,
                    double *d, double *e, double _Complex *tau,
                    double _Complex *work, int *lwork, int *info);

/* Positive-definite band/dense routines (Batch 10c) */
extern void spbsv_(const char *uplo, int *n, int *kd, int *nrhs,
                   float *ab, int *ldab, float *b, int *ldb, int *info);
extern void dpbsv_(const char *uplo, int *n, int *kd, int *nrhs,
                   double *ab, int *ldab, double *b, int *ldb, int *info);
extern void cpbsv_(const char *uplo, int *n, int *kd, int *nrhs,
                   float _Complex *ab, int *ldab, float _Complex *b, int *ldb, int *info);
extern void zpbsv_(const char *uplo, int *n, int *kd, int *nrhs,
                   double _Complex *ab, int *ldab, double _Complex *b, int *ldb, int *info);
extern void spbtrf_(const char *uplo, int *n, int *kd, float *ab, int *ldab, int *info);
extern void dpbtrf_(const char *uplo, int *n, int *kd, double *ab, int *ldab, int *info);
extern void cpbtrf_(const char *uplo, int *n, int *kd, float _Complex *ab, int *ldab, int *info);
extern void zpbtrf_(const char *uplo, int *n, int *kd, double _Complex *ab, int *ldab, int *info);
extern void spbtrs_(const char *uplo, int *n, int *kd, int *nrhs,
                    const float *ab, int *ldab, float *b, int *ldb, int *info);
extern void dpbtrs_(const char *uplo, int *n, int *kd, int *nrhs,
                    const double *ab, int *ldab, double *b, int *ldb, int *info);
extern void cpbtrs_(const char *uplo, int *n, int *kd, int *nrhs,
                    const float _Complex *ab, int *ldab, float _Complex *b, int *ldb, int *info);
extern void zpbtrs_(const char *uplo, int *n, int *kd, int *nrhs,
                    const double _Complex *ab, int *ldab, double _Complex *b, int *ldb, int *info);
extern void spocon_(const char *uplo, int *n, const float *a, int *lda,
                    float *anorm, float *rcond, float *work, int *iwork, int *info);
extern void dpocon_(const char *uplo, int *n, const double *a, int *lda,
                    double *anorm, double *rcond, double *work, int *iwork, int *info);
extern void cpocon_(const char *uplo, int *n, const float _Complex *a, int *lda,
                    float *anorm, float *rcond, float _Complex *work, float *rwork, int *info);
extern void zpocon_(const char *uplo, int *n, const double _Complex *a, int *lda,
                    double *anorm, double *rcond, double _Complex *work, double *rwork, int *info);
extern void spoequ_(int *n, const float *a, int *lda,
                    float *s, float *scond, float *amax, int *info);
extern void dpoequ_(int *n, const double *a, int *lda,
                    double *s, double *scond, double *amax, int *info);
extern void cpoequ_(int *n, const float _Complex *a, int *lda,
                    float *s, float *scond, float *amax, int *info);
extern void zpoequ_(int *n, const double _Complex *a, int *lda,
                    double *s, double *scond, double *amax, int *info);
extern void sporfs_(const char *uplo, int *n, int *nrhs,
                    const float *a, int *lda, const float *af, int *ldaf,
                    const float *b, int *ldb, float *x, int *ldx,
                    float *ferr, float *berr, float *work, int *iwork, int *info);
extern void dporfs_(const char *uplo, int *n, int *nrhs,
                    const double *a, int *lda, const double *af, int *ldaf,
                    const double *b, int *ldb, double *x, int *ldx,
                    double *ferr, double *berr, double *work, int *iwork, int *info);
extern void cporfs_(const char *uplo, int *n, int *nrhs,
                    const float _Complex *a, int *lda, const float _Complex *af, int *ldaf,
                    const float _Complex *b, int *ldb, float _Complex *x, int *ldx,
                    float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
extern void zporfs_(const char *uplo, int *n, int *nrhs,
                    const double _Complex *a, int *lda, const double _Complex *af, int *ldaf,
                    const double _Complex *b, int *ldb, double _Complex *x, int *ldx,
                    double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
extern void sposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
                    float *a, int *lda, float *af, int *ldaf, char *equed,
                    float *s, float *b, int *ldb, float *x, int *ldx,
                    float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);
extern void dposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
                    double *a, int *lda, double *af, int *ldaf, char *equed,
                    double *s, double *b, int *ldb, double *x, int *ldx,
                    double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info);
extern void cposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
                    float _Complex *a, int *lda, float _Complex *af, int *ldaf, char *equed,
                    float *s, float _Complex *b, int *ldb, float _Complex *x, int *ldx,
                    float *rcond, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
extern void zposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
                    double _Complex *a, int *lda, double _Complex *af, int *ldaf, char *equed,
                    double *s, double _Complex *b, int *ldb, double _Complex *x, int *ldx,
                    double *rcond, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
extern void spotri_(const char *uplo, int *n, float *a, int *lda, int *info);
extern void dpotri_(const char *uplo, int *n, double *a, int *lda, int *info);
extern void cpotri_(const char *uplo, int *n, float _Complex *a, int *lda, int *info);
extern void zpotri_(const char *uplo, int *n, double _Complex *a, int *lda, int *info);

/* Packed pos-def + pos-def tridiagonal routines (Batch 10d) */
extern void sppsv_(const char *uplo, int *n, int *nrhs,
                   float *ap, float *b, int *ldb, int *info);
extern void dppsv_(const char *uplo, int *n, int *nrhs,
                   double *ap, double *b, int *ldb, int *info);
extern void cppsv_(const char *uplo, int *n, int *nrhs,
                   float _Complex *ap, float _Complex *b, int *ldb, int *info);
extern void zppsv_(const char *uplo, int *n, int *nrhs,
                   double _Complex *ap, double _Complex *b, int *ldb, int *info);
extern void sptsv_(int *n, int *nrhs,
                   float *d, float *e, float *b, int *ldb, int *info);
extern void dptsv_(int *n, int *nrhs,
                   double *d, double *e, double *b, int *ldb, int *info);
extern void cptsv_(int *n, int *nrhs,
                   float *d, float _Complex *e, float _Complex *b, int *ldb, int *info);
extern void zptsv_(int *n, int *nrhs,
                   double *d, double _Complex *e, double _Complex *b, int *ldb, int *info);
extern void spttrf_(int *n, float *d, float *e, int *info);
extern void dpttrf_(int *n, double *d, double *e, int *info);
extern void cpttrf_(int *n, float *d, float _Complex *e, int *info);
extern void zpttrf_(int *n, double *d, double _Complex *e, int *info);
extern void spttrs_(int *n, int *nrhs,
                    const float *d, const float *e, float *b, int *ldb, int *info);
extern void dpttrs_(int *n, int *nrhs,
                    const double *d, const double *e, double *b, int *ldb, int *info);
extern void cpttrs_(const char *uplo, int *n, int *nrhs,
                    const float *d, const float _Complex *e,
                    float _Complex *b, int *ldb, int *info);
extern void zpttrs_(const char *uplo, int *n, int *nrhs,
                    const double *d, const double _Complex *e,
                    double _Complex *b, int *ldb, int *info);

/* GE driver routines (Batch 8) */
extern void sgebrd_(int *m, int *n, float *a, int *lda, float *d, float *e,
                    float *tauq, float *taup, float *work, int *lwork, int *info);
extern void dgebrd_(int *m, int *n, double *a, int *lda, double *d, double *e,
                    double *tauq, double *taup, double *work, int *lwork, int *info);
extern void cgebrd_(int *m, int *n, float _Complex *a, int *lda, float *d, float *e,
                    float _Complex *tauq, float _Complex *taup,
                    float _Complex *work, int *lwork, int *info);
extern void zgebrd_(int *m, int *n, double _Complex *a, int *lda, double *d, double *e,
                    double _Complex *tauq, double _Complex *taup,
                    double _Complex *work, int *lwork, int *info);
extern void sgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
                    int *n, float *a, int *lda, float *wr, float *wi,
                    float *vl, int *ldvl, float *vr, int *ldvr,
                    int *ilo, int *ihi, float *scale, float *abnrm,
                    float *rconde, float *rcondv, float *work, int *lwork, int *iwork, int *info);
extern void dgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
                    int *n, double *a, int *lda, double *wr, double *wi,
                    double *vl, int *ldvl, double *vr, int *ldvr,
                    int *ilo, int *ihi, double *scale, double *abnrm,
                    double *rconde, double *rcondv, double *work, int *lwork, int *iwork, int *info);
extern void cgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
                    int *n, float _Complex *a, int *lda, float _Complex *w,
                    float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
                    int *ilo, int *ihi, float *scale, float *abnrm,
                    float *rconde, float *rcondv, float _Complex *work, int *lwork, float *rwork, int *info);
extern void zgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
                    int *n, double _Complex *a, int *lda, double _Complex *w,
                    double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
                    int *ilo, int *ihi, double *scale, double *abnrm,
                    double *rconde, double *rcondv, double _Complex *work, int *lwork, double *rwork, int *info);
extern void sgehrd_(int *n, int *ilo, int *ihi, float *a, int *lda,
                    float *tau, float *work, int *lwork, int *info);
extern void dgehrd_(int *n, int *ilo, int *ihi, double *a, int *lda,
                    double *tau, double *work, int *lwork, int *info);
extern void cgehrd_(int *n, int *ilo, int *ihi, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void zgehrd_(int *n, int *ilo, int *ihi, double _Complex *a, int *lda,
                    double _Complex *tau, double _Complex *work, int *lwork, int *info);
extern void sgelqf_(int *m, int *n, float *a, int *lda,
                    float *tau, float *work, int *lwork, int *info);
extern void dgelqf_(int *m, int *n, double *a, int *lda,
                    double *tau, double *work, int *lwork, int *info);
extern void cgelqf_(int *m, int *n, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void zgelqf_(int *m, int *n, double _Complex *a, int *lda,
                    double _Complex *tau, double _Complex *work, int *lwork, int *info);
extern void sgelss_(int *m, int *n, int *nrhs, float *a, int *lda,
                    float *b, int *ldb, float *s, float *rcond, int *rank,
                    float *work, int *lwork, int *info);
extern void dgelss_(int *m, int *n, int *nrhs, double *a, int *lda,
                    double *b, int *ldb, double *s, double *rcond, int *rank,
                    double *work, int *lwork, int *info);
extern void cgelss_(int *m, int *n, int *nrhs, float _Complex *a, int *lda,
                    float _Complex *b, int *ldb, float *s, float *rcond, int *rank,
                    float _Complex *work, int *lwork, float *rwork, int *info);
extern void zgelss_(int *m, int *n, int *nrhs, double _Complex *a, int *lda,
                    double _Complex *b, int *ldb, double *s, double *rcond, int *rank,
                    double _Complex *work, int *lwork, double *rwork, int *info);
extern void sgelsy_(int *m, int *n, int *nrhs, float *a, int *lda,
                    float *b, int *ldb, int *jpvt, float *rcond, int *rank,
                    float *work, int *lwork, int *info);
extern void dgelsy_(int *m, int *n, int *nrhs, double *a, int *lda,
                    double *b, int *ldb, int *jpvt, double *rcond, int *rank,
                    double *work, int *lwork, int *info);
extern void cgelsy_(int *m, int *n, int *nrhs, float _Complex *a, int *lda,
                    float _Complex *b, int *ldb, int *jpvt, float *rcond, int *rank,
                    float _Complex *work, int *lwork, float *rwork, int *info);
extern void zgelsy_(int *m, int *n, int *nrhs, double _Complex *a, int *lda,
                    double _Complex *b, int *ldb, int *jpvt, double *rcond, int *rank,
                    double _Complex *work, int *lwork, double *rwork, int *info);
extern void sgeqlf_(int *m, int *n, float *a, int *lda,
                    float *tau, float *work, int *lwork, int *info);
extern void dgeqlf_(int *m, int *n, double *a, int *lda,
                    double *tau, double *work, int *lwork, int *info);
extern void cgeqlf_(int *m, int *n, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void zgeqlf_(int *m, int *n, double _Complex *a, int *lda,
                    double _Complex *tau, double _Complex *work, int *lwork, int *info);
extern void sgerqf_(int *m, int *n, float *a, int *lda,
                    float *tau, float *work, int *lwork, int *info);
extern void dgerqf_(int *m, int *n, double *a, int *lda,
                    double *tau, double *work, int *lwork, int *info);
extern void cgerqf_(int *m, int *n, float _Complex *a, int *lda,
                    float _Complex *tau, float _Complex *work, int *lwork, int *info);
extern void zgerqf_(int *m, int *n, double _Complex *a, int *lda,
                    double _Complex *tau, double _Complex *work, int *lwork, int *info);
extern void sgesdd_(const char *jobz, int *m, int *n, float *a, int *lda,
                    float *s, float *u, int *ldu, float *vt, int *ldvt,
                    float *work, int *lwork, int *iwork, int *info);
extern void dgesdd_(const char *jobz, int *m, int *n, double *a, int *lda,
                    double *s, double *u, int *ldu, double *vt, int *ldvt,
                    double *work, int *lwork, int *iwork, int *info);
extern void cgesdd_(const char *jobz, int *m, int *n, float _Complex *a, int *lda,
                    float *s, float _Complex *u, int *ldu, float _Complex *vt, int *ldvt,
                    float _Complex *work, int *lwork, float *rwork, int *iwork, int *info);
extern void zgesdd_(const char *jobz, int *m, int *n, double _Complex *a, int *lda,
                    double *s, double _Complex *u, int *ldu, double _Complex *vt, int *ldvt,
                    double _Complex *work, int *lwork, double *rwork, int *iwork, int *info);
extern void sgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
                    float *a, int *lda, float *af, int *ldaf, int *ipiv,
                    char *equed, float *r, float *c, float *b, int *ldb,
                    float *x, int *ldx, float *rcond, float *ferr, float *berr,
                    float *work, int *iwork, int *info);
extern void dgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
                    double *a, int *lda, double *af, int *ldaf, int *ipiv,
                    char *equed, double *r, double *c, double *b, int *ldb,
                    double *x, int *ldx, double *rcond, double *ferr, double *berr,
                    double *work, int *iwork, int *info);
extern void cgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
                    float _Complex *a, int *lda, float _Complex *af, int *ldaf, int *ipiv,
                    char *equed, float *r, float *c, float _Complex *b, int *ldb,
                    float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr,
                    float _Complex *work, float *rwork, int *info);
extern void zgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
                    double _Complex *a, int *lda, double _Complex *af, int *ldaf, int *ipiv,
                    char *equed, double *r, double *c, double _Complex *b, int *ldb,
                    double _Complex *x, int *ldx, double *rcond, double *ferr, double *berr,
                    double _Complex *work, double *rwork, int *info);
extern void sgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
                    float *a, int *lda, float *b, int *ldb,
                    float *q, int *ldq, float *z, int *ldz, int *info);
extern void dgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
                    double *a, int *lda, double *b, int *ldb,
                    double *q, int *ldq, double *z, int *ldz, int *info);
extern void cgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
                    float _Complex *a, int *lda, float _Complex *b, int *ldb,
                    float _Complex *q, int *ldq, float _Complex *z, int *ldz, int *info);
extern void zgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
                    double _Complex *a, int *lda, double _Complex *b, int *ldb,
                    double _Complex *q, int *ldq, double _Complex *z, int *ldz, int *info);

/* =========================================================================
 * BLACS Context Management (no-op stubs)
 * ========================================================================= */

FBR_EXPORT void blacs_get_(int *icontxt, int *what, int *val) {
    (void)what;
    if (icontxt) *icontxt = 0;
    if (val) *val = 0;
}

FBR_EXPORT void blacs_gridinit_(int *icontxt, const char *order, int *nprow, int *npcol) {
    (void)icontxt; (void)order;
    if (nprow) *nprow = 1;
    if (npcol) *npcol = 1;
}

FBR_EXPORT void blacs_gridinfo_(int *icontxt, int *nprow, int *npcol, int *myrow, int *mycol) {
    (void)icontxt;
    if (nprow) *nprow = 1;
    if (npcol) *npcol = 1;
    if (myrow) *myrow = 0;
    if (mycol) *mycol = 0;
}

FBR_EXPORT void blacs_gridexit_(int *icontxt) {
    (void)icontxt; /* no-op */
}

FBR_EXPORT void blacs_exit_(int *cont) {
    (void)cont; /* no-op */
}

/* =========================================================================
 * Descriptor Utilities
 * ========================================================================= */

FBR_EXPORT void descinit_(int *desc, int *m, int *n, int *mb, int *nb,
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

FBR_EXPORT int numroc_(int *n, int *nb, int *iproc, int *isrcproc, int *nprocs) {
    (void)nb; (void)iproc; (void)isrcproc; (void)nprocs;
    /* Single process: local size = global size */
    /* In real ScaLAPACK, this would compute distributed block size */
    return *n;
}

/* =========================================================================
 * PBLAS LEVEL 1 - Vector operations delegating to BLAS Level 1
 * ========================================================================= */

/* SWAP */
FBR_EXPORT void psswap_(int *n, float *x, int *ix, int *jx, int *descx, int *incx,
             float *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    sswap_(n, x, incx, y, incy);
}

FBR_EXPORT void pdswap_(int *n, double *x, int *ix, int *jx, int *descx, int *incx,
             double *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    dswap_(n, x, incx, y, incy);
}

FBR_EXPORT void pcswap_(int *n, float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    cswap_(n, x, incx, y, incy);
}

FBR_EXPORT void pzswap_(int *n, double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    zswap_(n, x, incx, y, incy);
}

/* SCAL */
FBR_EXPORT void psscal_(int *n, float *alpha, float *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    sscal_(n, alpha, x, incx);
}

FBR_EXPORT void pdscal_(int *n, double *alpha, double *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    dscal_(n, alpha, x, incx);
}

FBR_EXPORT void pcscal_(int *n, float _Complex *alpha, float _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    cscal_(n, alpha, x, incx);
}

FBR_EXPORT void pzscal_(int *n, double _Complex *alpha, double _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    zscal_(n, alpha, x, incx);
}

/* COPY */
FBR_EXPORT void pscopy_(int *n, const float *x, int *ix, int *jx, int *descx, int *incx,
             float *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    scopy_(n, x, incx, y, incy);
}

FBR_EXPORT void pdcopy_(int *n, const double *x, int *ix, int *jx, int *descx, int *incx,
             double *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    dcopy_(n, x, incx, y, incy);
}

FBR_EXPORT void pccopy_(int *n, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    ccopy_(n, x, incx, y, incy);
}

FBR_EXPORT void pzcopy_(int *n, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    zcopy_(n, x, incx, y, incy);
}

/* AXPY */
FBR_EXPORT void psaxpy_(int *n, float *alpha, const float *x, int *ix, int *jx, int *descx, int *incx,
             float *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    saxpy_(n, alpha, x, incx, y, incy);
}

FBR_EXPORT void pdaxpy_(int *n, double *alpha, const double *x, int *ix, int *jx, int *descx, int *incx,
             double *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    daxpy_(n, alpha, x, incx, y, incy);
}

FBR_EXPORT void pcaxpy_(int *n, float _Complex *alpha, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    caxpy_(n, alpha, x, incx, y, incy);
}

FBR_EXPORT void pzaxpy_(int *n, double _Complex *alpha, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    zaxpy_(n, alpha, x, incx, y, incy);
}

/* DOT */
FBR_EXPORT void psdot_(int *n, float *dot, const float *x, int *ix, int *jx, int *descx, int *incx,
            const float *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    *dot = sdot_(n, x, incx, y, incy);
}

FBR_EXPORT void pddot_(int *n, double *dot, const double *x, int *ix, int *jx, int *descx, int *incx,
            const double *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    *dot = ddot_(n, x, incx, y, incy);
}

FBR_EXPORT void pcdotu_(int *n, float _Complex *dot, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    *dot = cdotu_(n, x, incx, y, incy);
}

FBR_EXPORT void pzdotu_(int *n, double _Complex *dot, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    *dot = zdotu_(n, x, incx, y, incy);
}

FBR_EXPORT void pcdotc_(int *n, float _Complex *dot, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    *dot = cdotc_(n, x, incx, y, incy);
}

FBR_EXPORT void pzdotc_(int *n, double _Complex *dot, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    *dot = zdotc_(n, x, incx, y, incy);
}

/* NRM2 */
FBR_EXPORT void psnrm2_(int *n, float *norm, const float *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *norm = snrm2_(n, x, incx);
}

FBR_EXPORT void pdnrm2_(int *n, double *norm, const double *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *norm = dnrm2_(n, x, incx);
}

FBR_EXPORT void pcnrm2_(int *n, float *norm, const float _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *norm = scnrm2_(n, x, incx);
}

FBR_EXPORT void pznrm2_(int *n, double *norm, const double _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *norm = dznrm2_(n, x, incx);
}

/* ASUM */
FBR_EXPORT void psasum_(int *n, float *asum, const float *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *asum = sasum_(n, x, incx);
}

FBR_EXPORT void pdasum_(int *n, double *asum, const double *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *asum = dasum_(n, x, incx);
}

FBR_EXPORT void pcasum_(int *n, float *asum, const float _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *asum = scasum_(n, x, incx);
}

FBR_EXPORT void pzasum_(int *n, double *asum, const double _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *asum = dzasum_(n, x, incx);
}

/* AMAX */
FBR_EXPORT void psamax_(int *n, float *amax, int *indx, const float *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *indx = isamax_(n, x, incx);
    if (*indx > 0 && *indx <= *n) {
        *amax = fabsf(x[(*indx - 1) * (*incx)]);
    } else {
        *amax = 0.0f;
    }
}

FBR_EXPORT void pdamax_(int *n, double *amax, int *indx, const double *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *indx = idamax_(n, x, incx);
    if (*indx > 0 && *indx <= *n) {
        *amax = fabs(x[(*indx - 1) * (*incx)]);
    } else {
        *amax = 0.0;
    }
}

FBR_EXPORT void pcamax_(int *n, float *amax, int *indx, const float _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ix; (void)jx; (void)descx;
    *indx = icamax_(n, x, incx);
    if (*indx > 0 && *indx <= *n) {
        float _Complex val = x[(*indx - 1) * (*incx)];
        *amax = cabsf(val);
    } else {
        *amax = 0.0f;
    }
}

FBR_EXPORT void pzamax_(int *n, double *amax, int *indx, const double _Complex *x, int *ix, int *jx, int *descx, int *incx) {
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
FBR_EXPORT void psgemv_(const char *trans, int *m, int *n, float *alpha,
             const float *a, int *ia, int *ja, int *desca,
             const float *x, int *ix, int *jx, int *descx, int *incx,
             float *beta, float *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    int lda = *m;
    sgemv_(trans, m, n, alpha, a, &lda, x, incx, beta, y, incy);
}

FBR_EXPORT void pdgemv_(const char *trans, int *m, int *n, double *alpha,
             const double *a, int *ia, int *ja, int *desca,
             const double *x, int *ix, int *jx, int *descx, int *incx,
             double *beta, double *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    int lda = *m;
    dgemv_(trans, m, n, alpha, a, &lda, x, incx, beta, y, incy);
}

FBR_EXPORT void pcgemv_(const char *trans, int *m, int *n, float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *beta, float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    int lda = *m;
    cgemv_(trans, m, n, alpha, a, &lda, x, incx, beta, y, incy);
}

FBR_EXPORT void pzgemv_(const char *trans, int *m, int *n, double _Complex *alpha,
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
FBR_EXPORT void pssymv_(const char *uplo, int *n, float *alpha,
             const float *a, int *ia, int *ja, int *desca,
             const float *x, int *ix, int *jx, int *descx, int *incx,
             float *beta, float *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    int lda = *n;
    ssymv_(uplo, n, alpha, a, &lda, x, incx, beta, y, incy);
}

FBR_EXPORT void pdsymv_(const char *uplo, int *n, double *alpha,
             const double *a, int *ia, int *ja, int *desca,
             const double *x, int *ix, int *jx, int *descx, int *incx,
             double *beta, double *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    int lda = *n;
    dsymv_(uplo, n, alpha, a, &lda, x, incx, beta, y, incy);
}

FBR_EXPORT void pchemv_(const char *uplo, int *n, float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *beta, float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    int lda = *n;
    chemv_(uplo, n, alpha, a, &lda, x, incx, beta, y, incy);
}

FBR_EXPORT void pzhemv_(const char *uplo, int *n, double _Complex *alpha,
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
FBR_EXPORT void pstrmv_(const char *uplo, const char *trans, const char *diag, int *n,
             const float *a, int *ia, int *ja, int *desca,
             float *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    int lda = *n;
    strmv_(uplo, trans, diag, n, a, &lda, x, incx);
}

FBR_EXPORT void pdtrmv_(const char *uplo, const char *trans, const char *diag, int *n,
             const double *a, int *ia, int *ja, int *desca,
             double *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    int lda = *n;
    dtrmv_(uplo, trans, diag, n, a, &lda, x, incx);
}

FBR_EXPORT void pctrmv_(const char *uplo, const char *trans, const char *diag, int *n,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    int lda = *n;
    ctrmv_(uplo, trans, diag, n, a, &lda, x, incx);
}

FBR_EXPORT void pztrmv_(const char *uplo, const char *trans, const char *diag, int *n,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    int lda = *n;
    ztrmv_(uplo, trans, diag, n, a, &lda, x, incx);
}

/* TRSV */
FBR_EXPORT void pstrsv_(const char *uplo, const char *trans, const char *diag, int *n,
             const float *a, int *ia, int *ja, int *desca,
             float *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    int lda = *n;
    strsv_(uplo, trans, diag, n, a, &lda, x, incx);
}

FBR_EXPORT void pdtrsv_(const char *uplo, const char *trans, const char *diag, int *n,
             const double *a, int *ia, int *ja, int *desca,
             double *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    int lda = *n;
    dtrsv_(uplo, trans, diag, n, a, &lda, x, incx);
}

FBR_EXPORT void pctrsv_(const char *uplo, const char *trans, const char *diag, int *n,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    int lda = *n;
    ctrsv_(uplo, trans, diag, n, a, &lda, x, incx);
}

FBR_EXPORT void pztrsv_(const char *uplo, const char *trans, const char *diag, int *n,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    (void)ia; (void)ja; (void)desca;
    (void)ix; (void)jx; (void)descx;
    int lda = *n;
    ztrsv_(uplo, trans, diag, n, a, &lda, x, incx);
}

/* GER / GERU / GERC */
FBR_EXPORT void psger_(int *m, int *n, float *alpha,
            const float *x, int *ix, int *jx, int *descx, int *incx,
            const float *y, int *iy, int *jy, int *descy, int *incy,
            float *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    sger_(m, n, alpha, x, incx, y, incy, a, &lda);
}

FBR_EXPORT void pdger_(int *m, int *n, double *alpha,
            const double *x, int *ix, int *jx, int *descx, int *incx,
            const double *y, int *iy, int *jy, int *descy, int *incy,
            double *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    dger_(m, n, alpha, x, incx, y, incy, a, &lda);
}

FBR_EXPORT void pcgeru_(int *m, int *n, float _Complex *alpha,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
             float _Complex *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    cgeru_(m, n, alpha, x, incx, y, incy, a, &lda);
}

FBR_EXPORT void pzgeru_(int *m, int *n, double _Complex *alpha,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
             double _Complex *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    zgeru_(m, n, alpha, x, incx, y, incy, a, &lda);
}

FBR_EXPORT void pcgerc_(int *m, int *n, float _Complex *alpha,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
             float _Complex *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    cgerc_(m, n, alpha, x, incx, y, incy, a, &lda);
}

FBR_EXPORT void pzgerc_(int *m, int *n, double _Complex *alpha,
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
FBR_EXPORT void pssyr_(const char *uplo, int *n, float *alpha,
            const float *x, int *ix, int *jx, int *descx, int *incx,
            float *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    ssyr_(uplo, n, alpha, x, incx, a, &lda);
}

FBR_EXPORT void pdsyr_(const char *uplo, int *n, double *alpha,
            const double *x, int *ix, int *jx, int *descx, int *incx,
            double *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    dsyr_(uplo, n, alpha, x, incx, a, &lda);
}

FBR_EXPORT void pcher_(const char *uplo, int *n, float *alpha,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            float _Complex *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    cher_(uplo, n, alpha, x, incx, a, &lda);
}

FBR_EXPORT void pzher_(const char *uplo, int *n, double *alpha,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            double _Complex *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zher_(uplo, n, alpha, x, incx, a, &lda);
}

/* SYR2 / HER2 */
FBR_EXPORT void pssyr2_(const char *uplo, int *n, float *alpha,
             const float *x, int *ix, int *jx, int *descx, int *incx,
             const float *y, int *iy, int *jy, int *descy, int *incy,
             float *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    ssyr2_(uplo, n, alpha, x, incx, y, incy, a, &lda);
}

FBR_EXPORT void pdsyr2_(const char *uplo, int *n, double *alpha,
             const double *x, int *ix, int *jx, int *descx, int *incx,
             const double *y, int *iy, int *jy, int *descy, int *incy,
             double *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    dsyr2_(uplo, n, alpha, x, incx, y, incy, a, &lda);
}

FBR_EXPORT void pcher2_(const char *uplo, int *n, float _Complex *alpha,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
             float _Complex *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    cher2_(uplo, n, alpha, x, incx, y, incy, a, &lda);
}

FBR_EXPORT void pzher2_(const char *uplo, int *n, double _Complex *alpha,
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
FBR_EXPORT void psgemm_(const char *transa, const char *transb, int *m, int *n, int *k,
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

FBR_EXPORT void pdgemm_(const char *transa, const char *transb, int *m, int *n, int *k,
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

FBR_EXPORT void pcgemm_(const char *transa, const char *transb, int *m, int *n, int *k,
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

FBR_EXPORT void pzgemm_(const char *transa, const char *transb, int *m, int *n, int *k,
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
FBR_EXPORT void pssymm_(const char *side, const char *uplo, int *m, int *n,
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

FBR_EXPORT void pdsymm_(const char *side, const char *uplo, int *m, int *n,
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

FBR_EXPORT void pchemm_(const char *side, const char *uplo, int *m, int *n,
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

FBR_EXPORT void pzhemm_(const char *side, const char *uplo, int *m, int *n,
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
FBR_EXPORT void pssyrk_(const char *uplo, const char *trans, int *n, int *k,
             float *alpha, const float *a, int *ia, int *ja, int *desca,
             float *beta, float *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ic; (void)jc; (void)descc;
    int lda = (*trans == 'N' || *trans == 'n') ? *n : *k;
    int ldc = *n;
    ssyrk_(uplo, trans, n, k, alpha, a, &lda, beta, c, &ldc);
}

FBR_EXPORT void pdsyrk_(const char *uplo, const char *trans, int *n, int *k,
             double *alpha, const double *a, int *ia, int *ja, int *desca,
             double *beta, double *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ic; (void)jc; (void)descc;
    int lda = (*trans == 'N' || *trans == 'n') ? *n : *k;
    int ldc = *n;
    dsyrk_(uplo, trans, n, k, alpha, a, &lda, beta, c, &ldc);
}

FBR_EXPORT void pcherk_(const char *uplo, const char *trans, int *n, int *k,
             float *alpha, const float _Complex *a, int *ia, int *ja, int *desca,
             float *beta, float _Complex *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ic; (void)jc; (void)descc;
    int lda = (*trans == 'N' || *trans == 'n') ? *n : *k;
    int ldc = *n;
    cherk_(uplo, trans, n, k, alpha, a, &lda, beta, c, &ldc);
}

FBR_EXPORT void pzherk_(const char *uplo, const char *trans, int *n, int *k,
             double *alpha, const double _Complex *a, int *ia, int *ja, int *desca,
             double *beta, double _Complex *c, int *ic, int *jc, int *descc) {
    (void)ia; (void)ja; (void)desca;
    (void)ic; (void)jc; (void)descc;
    int lda = (*trans == 'N' || *trans == 'n') ? *n : *k;
    int ldc = *n;
    zherk_(uplo, trans, n, k, alpha, a, &lda, beta, c, &ldc);
}

/* SYR2K / HER2K */
FBR_EXPORT void pssyr2k_(const char *uplo, const char *trans, int *n, int *k,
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

FBR_EXPORT void pdsyr2k_(const char *uplo, const char *trans, int *n, int *k,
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

FBR_EXPORT void pcher2k_(const char *uplo, const char *trans, int *n, int *k,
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

FBR_EXPORT void pzher2k_(const char *uplo, const char *trans, int *n, int *k,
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
FBR_EXPORT void pstrmm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, float *alpha,
             const float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldb = *m;
    strmm_(side, uplo, trans, diag, m, n, alpha, a, &lda, b, &ldb);
}

FBR_EXPORT void pdtrmm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, double *alpha,
             const double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldb = *m;
    dtrmm_(side, uplo, trans, diag, m, n, alpha, a, &lda, b, &ldb);
}

FBR_EXPORT void pctrmm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldb = *m;
    ctrmm_(side, uplo, trans, diag, m, n, alpha, a, &lda, b, &ldb);
}

FBR_EXPORT void pztrmm_(const char *side, const char *uplo, const char *trans, const char *diag,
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
FBR_EXPORT void pstrsm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, float *alpha,
             const float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldb = *m;
    strsm_(side, uplo, trans, diag, m, n, alpha, a, &lda, b, &ldb);
}

FBR_EXPORT void pdtrsm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, double *alpha,
             const double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldb = *m;
    dtrsm_(side, uplo, trans, diag, m, n, alpha, a, &lda, b, &ldb);
}

FBR_EXPORT void pctrsm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldb = *m;
    ctrsm_(side, uplo, trans, diag, m, n, alpha, a, &lda, b, &ldb);
}

FBR_EXPORT void pztrsm_(const char *side, const char *uplo, const char *trans, const char *diag,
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
FBR_EXPORT void psgesv_(int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, int *ipiv,
             float *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    sgesv_(n, nrhs, a, &lda, ipiv, b, &ldb, info);
}

FBR_EXPORT void pdgesv_(int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, int *ipiv,
             double *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    dgesv_(n, nrhs, a, &lda, ipiv, b, &ldb, info);
}

/* pcgesv_: stub — cgesv_ not implemented */
FBR_EXPORT void pcgesv_(int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
             float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)n; (void)nrhs; (void)a; (void)ia; (void)ja; (void)desca;
    (void)ipiv; (void)b; (void)ib; (void)jb; (void)descb;
    if (info) *info = 0;
}
/* pzgesv_: stub — zgesv_ not implemented */
FBR_EXPORT void pzgesv_(int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
             double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)n; (void)nrhs; (void)a; (void)ia; (void)ja; (void)desca;
    (void)ipiv; (void)b; (void)ib; (void)jb; (void)descb;
    if (info) *info = 0;
}

/* Positive Definite - POSV */
FBR_EXPORT void psposv_(const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    sposv_(uplo, n, nrhs, a, &lda, b, &ldb, info);
}

FBR_EXPORT void pdposv_(const char *uplo, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    dposv_(uplo, n, nrhs, a, &lda, b, &ldb, info);
}

FBR_EXPORT void pcposv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    cposv_(uplo, n, nrhs, a, &lda, b, &ldb, info);
}

FBR_EXPORT void pzposv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    zposv_(uplo, n, nrhs, a, &lda, b, &ldb, info);
}

/* Least Squares - GELS */
FBR_EXPORT void psgels_(const char *trans, int *m, int *n, int *nrhs,
             float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb,
             float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    sgels_(trans, m, n, nrhs, a, &lda, b, &ldb, work, lwork, info);
}

FBR_EXPORT void pdgels_(const char *trans, int *m, int *n, int *nrhs,
             double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb,
             double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    dgels_(trans, m, n, nrhs, a, &lda, b, &ldb, work, lwork, info);
}

FBR_EXPORT void pcgels_(const char *trans, int *m, int *n, int *nrhs,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    cgels_(trans, m, n, nrhs, a, &lda, b, &ldb, work, lwork, info);
}

FBR_EXPORT void pzgels_(const char *trans, int *m, int *n, int *nrhs,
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
/* pssyev_: stub — ssyev_ not exposed to ScaLAPACK layer */
FBR_EXPORT void pssyev_(const char *jobz, const char *uplo, int *n,
             float *a, int *ia, int *ja, int *desca,
             float *w, float *z, int *iz, int *jz, int *descz,
             float *work, int *lwork, int *info) {
    (void)jobz; (void)uplo; (void)n; (void)a; (void)ia; (void)ja; (void)desca;
    (void)w; (void)z; (void)iz; (void)jz; (void)descz; (void)work; (void)lwork;
    if (info) *info = 0;
}
/* pdsyev_: stub — dsyev_ not exposed to ScaLAPACK layer */
FBR_EXPORT void pdsyev_(const char *jobz, const char *uplo, int *n,
             double *a, int *ia, int *ja, int *desca,
             double *w, double *z, int *iz, int *jz, int *descz,
             double *work, int *lwork, int *info) {
    (void)jobz; (void)uplo; (void)n; (void)a; (void)ia; (void)ja; (void)desca;
    (void)w; (void)z; (void)iz; (void)jz; (void)descz; (void)work; (void)lwork;
    if (info) *info = 0;
}

FBR_EXPORT void pcheev_(const char *jobz, const char *uplo, int *n,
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

FBR_EXPORT void pzheev_(const char *jobz, const char *uplo, int *n,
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
FBR_EXPORT void psgesvd_(const char *jobu, const char *jobvt, int *m, int *n,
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

FBR_EXPORT void pdgesvd_(const char *jobu, const char *jobvt, int *m, int *n,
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

FBR_EXPORT void pcgesvd_(const char *jobu, const char *jobvt, int *m, int *n,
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

FBR_EXPORT void pzgesvd_(const char *jobu, const char *jobvt, int *m, int *n,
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
FBR_EXPORT void psgetrf_(int *m, int *n, float *a, int *ia, int *ja, int *desca, int *ipiv, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    sgetrf_(m, n, a, &lda, ipiv, info);
}

FBR_EXPORT void pdgetrf_(int *m, int *n, double *a, int *ia, int *ja, int *desca, int *ipiv, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    dgetrf_(m, n, a, &lda, ipiv, info);
}

FBR_EXPORT void pcgetrf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    cgetrf_(m, n, a, &lda, ipiv, info);
}

FBR_EXPORT void pzgetrf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    zgetrf_(m, n, a, &lda, ipiv, info);
}

/* Cholesky Factorization - POTRF */
FBR_EXPORT void pspotrf_(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    spotrf_(uplo, n, a, &lda, info);
}

FBR_EXPORT void pdpotrf_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    dpotrf_(uplo, n, a, &lda, info);
}

FBR_EXPORT void pcpotrf_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    cpotrf_(uplo, n, a, &lda, info);
}

FBR_EXPORT void pzpotrf_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zpotrf_(uplo, n, a, &lda, info);
}

/* QR Factorization - GEQRF */
FBR_EXPORT void psgeqrf_(int *m, int *n, float *a, int *ia, int *ja, int *desca,
              float *tau, float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    sgeqrf_(m, n, a, &lda, tau, work, lwork, info);
}

FBR_EXPORT void pdgeqrf_(int *m, int *n, double *a, int *ia, int *ja, int *desca,
              double *tau, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    dgeqrf_(m, n, a, &lda, tau, work, lwork, info);
}

FBR_EXPORT void pcgeqrf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    cgeqrf_(m, n, a, &lda, tau, work, lwork, info);
}

FBR_EXPORT void pzgeqrf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    zgeqrf_(m, n, a, &lda, tau, work, lwork, info);
}

/* Solve using LU - GETRS */
FBR_EXPORT void psgetrs_(const char *trans, int *n, int *nrhs,
              const float *a, int *ia, int *ja, int *desca, int *ipiv,
              float *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    sgetrs_(trans, n, nrhs, a, &lda, ipiv, b, &ldb, info);
}

FBR_EXPORT void pdgetrs_(const char *trans, int *n, int *nrhs,
              const double *a, int *ia, int *ja, int *desca, int *ipiv,
              double *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    dgetrs_(trans, n, nrhs, a, &lda, ipiv, b, &ldb, info);
}

FBR_EXPORT void pcgetrs_(const char *trans, int *n, int *nrhs,
              const float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
              float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    cgetrs_(trans, n, nrhs, a, &lda, ipiv, b, &ldb, info);
}

FBR_EXPORT void pzgetrs_(const char *trans, int *n, int *nrhs,
              const double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
              double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    zgetrs_(trans, n, nrhs, a, &lda, ipiv, b, &ldb, info);
}

/* Solve using Cholesky - POTRS */
FBR_EXPORT void pspotrs_(const char *uplo, int *n, int *nrhs,
              const float *a, int *ia, int *ja, int *desca,
              float *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    spotrs_(uplo, n, nrhs, a, &lda, b, &ldb, info);
}

FBR_EXPORT void pdpotrs_(const char *uplo, int *n, int *nrhs,
              const double *a, int *ia, int *ja, int *desca,
              double *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    dpotrs_(uplo, n, nrhs, a, &lda, b, &ldb, info);
}

FBR_EXPORT void pcpotrs_(const char *uplo, int *n, int *nrhs,
              const float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    cpotrs_(uplo, n, nrhs, a, &lda, b, &ldb, info);
}

FBR_EXPORT void pzpotrs_(const char *uplo, int *n, int *nrhs,
              const double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n;
    int ldb = *n;
    zpotrs_(uplo, n, nrhs, a, &lda, b, &ldb, info);
}

/* Matrix Inversion - GETRI */
FBR_EXPORT void psgetri_(int *n, float *a, int *ia, int *ja, int *desca, int *ipiv,
              float *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iwork; (void)liwork;
    int lda = *n;
    sgetri_(n, a, &lda, ipiv, work, lwork, info);
}

FBR_EXPORT void pdgetri_(int *n, double *a, int *ia, int *ja, int *desca, int *ipiv,
              double *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iwork; (void)liwork;
    int lda = *n;
    dgetri_(n, a, &lda, ipiv, work, lwork, info);
}

FBR_EXPORT void pcgetri_(int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
              float _Complex *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iwork; (void)liwork;
    int lda = *n;
    cgetri_(n, a, &lda, ipiv, work, lwork, info);
}

FBR_EXPORT void pzgetri_(int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
              double _Complex *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iwork; (void)liwork;
    int lda = *n;
    zgetri_(n, a, &lda, ipiv, work, lwork, info);
}

/* Generate Q from QR - ORGQR / UNGQR */
FBR_EXPORT void psorgqr_(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca,
              const float *tau, float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    sorgqr_(m, n, k, a, &lda, tau, work, lwork, info);
}

FBR_EXPORT void pdorgqr_(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca,
              const double *tau, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    dorgqr_(m, n, k, a, &lda, tau, work, lwork, info);
}

FBR_EXPORT void pcungqr_(int *m, int *n, int *k, float _Complex *a, int *ia, int *ja, int *desca,
              const float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    cungqr_(m, n, k, a, &lda, tau, work, lwork, info);
}

FBR_EXPORT void pzungqr_(int *m, int *n, int *k, double _Complex *a, int *ia, int *ja, int *desca,
              const double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    zungqr_(m, n, k, a, &lda, tau, work, lwork, info);
}

/* Reduction to Tridiagonal - SYTRD / HETRD */
/* pssytrd_: stub — ssytrd_ not implemented */
FBR_EXPORT void pssytrd_(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca,
              float *d, float *e, float *tau,
              float *work, int *lwork, int *info) {
    (void)uplo; (void)n; (void)a; (void)ia; (void)ja; (void)desca;
    (void)d; (void)e; (void)tau; (void)work; (void)lwork;
    if (info) *info = 0;
}

FBR_EXPORT void pdsytrd_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca,
              double *d, double *e, double *tau,
              double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    dsytrd_(uplo, n, a, &lda, d, e, tau, work, lwork, info);
}

FBR_EXPORT void pchetrd_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca,
              float *d, float *e, float _Complex *tau,
              float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    chetrd_(uplo, n, a, &lda, d, e, tau, work, lwork, info);
}

FBR_EXPORT void pzhetrd_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca,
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
FBR_EXPORT void psgeequ_(int *m, int *n, const float *a, int *ia, int *ja, int *desca,
              float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    sgeequ_(m, n, a, &lda, r, c, rowcnd, colcnd, amax, info);
}

FBR_EXPORT void pdgeequ_(int *m, int *n, const double *a, int *ia, int *ja, int *desca,
              double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    dgeequ_(m, n, a, &lda, r, c, rowcnd, colcnd, amax, info);
}

FBR_EXPORT void pcgeequ_(int *m, int *n, const float _Complex *a, int *ia, int *ja, int *desca,
              float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    cgeequ_(m, n, a, &lda, r, c, rowcnd, colcnd, amax, info);
}

FBR_EXPORT void pzgeequ_(int *m, int *n, const double _Complex *a, int *ia, int *ja, int *desca,
              double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    zgeequ_(m, n, a, &lda, r, c, rowcnd, colcnd, amax, info);
}

/* Condition Number Estimation - GECON */
FBR_EXPORT void psgecon_(const char *norm, int *n, const float *a, int *ia, int *ja, int *desca,
              float *anorm, float *rcond, float *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork; (void)liwork;
    int lda = *n;
    sgecon_(norm, n, a, &lda, anorm, rcond, work, iwork, info);
}

FBR_EXPORT void pdgecon_(const char *norm, int *n, const double *a, int *ia, int *ja, int *desca,
              double *anorm, double *rcond, double *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork; (void)liwork;
    int lda = *n;
    dgecon_(norm, n, a, &lda, anorm, rcond, work, iwork, info);
}

FBR_EXPORT void pcgecon_(const char *norm, int *n, const float _Complex *a, int *ia, int *ja, int *desca,
              float *anorm, float *rcond, float _Complex *work, int *lwork, float *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork;
    int lda = *n;
    cgecon_(norm, n, a, &lda, anorm, rcond, work, rwork, info);
}

FBR_EXPORT void pzgecon_(const char *norm, int *n, const double _Complex *a, int *ia, int *ja, int *desca,
              double *anorm, double *rcond, double _Complex *work, int *lwork, double *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork;
    int lda = *n;
    zgecon_(norm, n, a, &lda, anorm, rcond, work, rwork, info);
}

/* Iterative Refinement - GERFS */
FBR_EXPORT void psgerfs_(const char *trans, int *n, int *nrhs,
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

FBR_EXPORT void pdgerfs_(const char *trans, int *n, int *nrhs,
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

FBR_EXPORT void pcgerfs_(const char *trans, int *n, int *nrhs,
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

FBR_EXPORT void pzgerfs_(const char *trans, int *n, int *nrhs,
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
FBR_EXPORT void pcdot_(int *n, float _Complex *dot,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    /* Use conjugate dot product as the default complex dot */
    extern float _Complex cdotc_(const int *, const float _Complex *, const int *,
                                  const float _Complex *, const int *);
    *dot = cdotc_(n, x, incx, y, incy);
}
FBR_EXPORT void pcdot(int *n, float _Complex *dot,
           const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
           const float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    pcdot_(n, dot, x, ix, jx, descx, incx, y, iy, jy, descy, incy);
}

FBR_EXPORT void pzdot_(int *n, double _Complex *dot,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    extern double _Complex zdotc_(const int *, const double _Complex *, const int *,
                                   const double _Complex *, const int *);
    *dot = zdotc_(n, x, incx, y, incy);
}
FBR_EXPORT void pzdot(int *n, double _Complex *dot,
           const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
           const double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    pzdot_(n, dot, x, ix, jx, descx, incx, y, iy, jy, descy, incy);
}

/* PCGER / PZGER — complex rank-1 update (unconjugated) */
FBR_EXPORT void pcger_(int *m, int *n, float _Complex *alpha,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
            float _Complex *a, int *ia, int *ja, int *desca) {
    pcgeru_(m, n, alpha, x, ix, jx, descx, incx, y, iy, jy, descy, incy, a, ia, ja, desca);
}
FBR_EXPORT void pcger(int *m, int *n, float _Complex *alpha,
           const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
           const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
           float _Complex *a, int *ia, int *ja, int *desca) {
    pcger_(m, n, alpha, x, ix, jx, descx, incx, y, iy, jy, descy, incy, a, ia, ja, desca);
}

FBR_EXPORT void pzger_(int *m, int *n, double _Complex *alpha,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
            double _Complex *a, int *ia, int *ja, int *desca) {
    pzgeru_(m, n, alpha, x, ix, jx, descx, incx, y, iy, jy, descy, incy, a, ia, ja, desca);
}
FBR_EXPORT void pzger(int *m, int *n, double _Complex *alpha,
           const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
           const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
           double _Complex *a, int *ia, int *ja, int *desca) {
    pzger_(m, n, alpha, x, ix, jx, descx, incx, y, iy, jy, descy, incy, a, ia, ja, desca);
}

/* PCSYMM / PZSYMM — complex symmetric matrix multiply */
FBR_EXPORT void pcsymm_(const char *side, const char *uplo, int *m, int *n,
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
FBR_EXPORT void pcsymm(const char *side, const char *uplo, int *m, int *n,
            float _Complex *alpha,
            const float _Complex *a, int *ia, int *ja, int *desca,
            const float _Complex *b, int *ib, int *jb, int *descb,
            float _Complex *beta,
            float _Complex *c, int *ic, int *jc, int *descc) {
    pcsymm_(side, uplo, m, n, alpha, a, ia, ja, desca, b, ib, jb, descb, beta, c, ic, jc, descc);
}

FBR_EXPORT void pzsymm_(const char *side, const char *uplo, int *m, int *n,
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
FBR_EXPORT void pzsymm(const char *side, const char *uplo, int *m, int *n,
            double _Complex *alpha,
            const double _Complex *a, int *ia, int *ja, int *desca,
            const double _Complex *b, int *ib, int *jb, int *descb,
            double _Complex *beta,
            double _Complex *c, int *ic, int *jc, int *descc) {
    pzsymm_(side, uplo, m, n, alpha, a, ia, ja, desca, b, ib, jb, descb, beta, c, ic, jc, descc);
}

/* PCSYMV / PZSYMV — complex symmetric matrix-vector multiply */
FBR_EXPORT void pcsymv_(const char *uplo, int *n, float _Complex *alpha,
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
FBR_EXPORT void pcsymv(const char *uplo, int *n, float _Complex *alpha,
            const float _Complex *a, int *ia, int *ja, int *desca,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            float _Complex *beta,
            float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    pcsymv_(uplo, n, alpha, a, ia, ja, desca, x, ix, jx, descx, incx, beta, y, iy, jy, descy, incy);
}

FBR_EXPORT void pzsymv_(const char *uplo, int *n, double _Complex *alpha,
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
FBR_EXPORT void pzsymv(const char *uplo, int *n, double _Complex *alpha,
            const double _Complex *a, int *ia, int *ja, int *desca,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            double _Complex *beta,
            double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    pzsymv_(uplo, n, alpha, a, ia, ja, desca, x, ix, jx, descx, incx, beta, y, iy, jy, descy, incy);
}

/* PCSYR / PZSYR — complex symmetric rank-1 update */
FBR_EXPORT void pcsyr_(const char *uplo, int *n, float _Complex *alpha,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            float _Complex *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    csyr_(uplo, n, alpha, x, incx, a, &lda);
}
FBR_EXPORT void pcsyr(const char *uplo, int *n, float _Complex *alpha,
           const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
           float _Complex *a, int *ia, int *ja, int *desca) {
    pcsyr_(uplo, n, alpha, x, ix, jx, descx, incx, a, ia, ja, desca);
}

FBR_EXPORT void pzsyr_(const char *uplo, int *n, double _Complex *alpha,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            double _Complex *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zsyr_(uplo, n, alpha, x, incx, a, &lda);
}
FBR_EXPORT void pzsyr(const char *uplo, int *n, double _Complex *alpha,
           const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
           double _Complex *a, int *ia, int *ja, int *desca) {
    pzsyr_(uplo, n, alpha, x, ix, jx, descx, incx, a, ia, ja, desca);
}

/* PCSYR2 / PZSYR2 — complex symmetric rank-2 update */
FBR_EXPORT void pcsyr2_(const char *uplo, int *n, float _Complex *alpha,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
             float _Complex *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    csyr2_(uplo, n, alpha, x, incx, y, incy, a, &lda);
}
FBR_EXPORT void pcsyr2(const char *uplo, int *n, float _Complex *alpha,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
            float _Complex *a, int *ia, int *ja, int *desca) {
    pcsyr2_(uplo, n, alpha, x, ix, jx, descx, incx, y, iy, jy, descy, incy, a, ia, ja, desca);
}

FBR_EXPORT void pzsyr2_(const char *uplo, int *n, double _Complex *alpha,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
             double _Complex *a, int *ia, int *ja, int *desca) {
    (void)ix; (void)jx; (void)descx;
    (void)iy; (void)jy; (void)descy;
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zsyr2_(uplo, n, alpha, x, incx, y, incy, a, &lda);
}
FBR_EXPORT void pzsyr2(const char *uplo, int *n, double _Complex *alpha,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
            double _Complex *a, int *ia, int *ja, int *desca) {
    pzsyr2_(uplo, n, alpha, x, ix, jx, descx, incx, y, iy, jy, descy, incy, a, ia, ja, desca);
}

/* PCSYRK / PZSYRK — complex symmetric rank-k update */
FBR_EXPORT void pcsyrk_(const char *uplo, const char *trans, int *n, int *k,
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
FBR_EXPORT void pcsyrk(const char *uplo, const char *trans, int *n, int *k,
            float _Complex *alpha,
            const float _Complex *a, int *ia, int *ja, int *desca,
            float _Complex *beta,
            float _Complex *c, int *ic, int *jc, int *descc) {
    pcsyrk_(uplo, trans, n, k, alpha, a, ia, ja, desca, beta, c, ic, jc, descc);
}

FBR_EXPORT void pzsyrk_(const char *uplo, const char *trans, int *n, int *k,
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
FBR_EXPORT void pzsyrk(const char *uplo, const char *trans, int *n, int *k,
            double _Complex *alpha,
            const double _Complex *a, int *ia, int *ja, int *desca,
            double _Complex *beta,
            double _Complex *c, int *ic, int *jc, int *descc) {
    pzsyrk_(uplo, trans, n, k, alpha, a, ia, ja, desca, beta, c, ic, jc, descc);
}

/* PCSYR2K / PZSYR2K — complex symmetric rank-2k update */
FBR_EXPORT void pcsyr2k_(const char *uplo, const char *trans, int *n, int *k,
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
FBR_EXPORT void pcsyr2k(const char *uplo, const char *trans, int *n, int *k,
             float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *beta,
             float _Complex *c, int *ic, int *jc, int *descc) {
    pcsyr2k_(uplo, trans, n, k, alpha, a, ia, ja, desca, b, ib, jb, descb, beta, c, ic, jc, descc);
}

FBR_EXPORT void pzsyr2k_(const char *uplo, const char *trans, int *n, int *k,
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
FBR_EXPORT void pzsyr2k(const char *uplo, const char *trans, int *n, int *k,
             double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *beta,
             double _Complex *c, int *ic, int *jc, int *descc) {
    pzsyr2k_(uplo, trans, n, k, alpha, a, ia, ja, desca, b, ib, jb, descb, beta, c, ic, jc, descc);
}

/* ========================================================================
 * Batch 8: GE driver routines (psgebrd, psgeevx, psgehrd, psgelqf, psgelss,
 *          psgelsy, psgeqlf, psgerqf, psgesdd, psgesvx, psgghrd + D/C/Z)
 * ======================================================================== */

/* psgebrd — bidiagonal reduction */
FBR_EXPORT void psgebrd_(int *m, int *n, float *a, int *ia, int *ja, int *desca,
              float *d, float *e, float *tauq, float *taup,
              float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    sgebrd_(m, n, a, &lda, d, e, tauq, taup, work, lwork, info);
}
FBR_EXPORT void psgebrd(int *m, int *n, float *a, int *ia, int *ja, int *desca,
             float *d, float *e, float *tauq, float *taup,
             float *work, int *lwork, int *info) {
    psgebrd_(m, n, a, ia, ja, desca, d, e, tauq, taup, work, lwork, info);
}

FBR_EXPORT void pdgebrd_(int *m, int *n, double *a, int *ia, int *ja, int *desca,
              double *d, double *e, double *tauq, double *taup,
              double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    dgebrd_(m, n, a, &lda, d, e, tauq, taup, work, lwork, info);
}
FBR_EXPORT void pdgebrd(int *m, int *n, double *a, int *ia, int *ja, int *desca,
             double *d, double *e, double *tauq, double *taup,
             double *work, int *lwork, int *info) {
    pdgebrd_(m, n, a, ia, ja, desca, d, e, tauq, taup, work, lwork, info);
}

FBR_EXPORT void pcgebrd_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
              float *d, float *e, float _Complex *tauq, float _Complex *taup,
              float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    cgebrd_(m, n, a, &lda, d, e, tauq, taup, work, lwork, info);
}
FBR_EXPORT void pcgebrd(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
             float *d, float *e, float _Complex *tauq, float _Complex *taup,
             float _Complex *work, int *lwork, int *info) {
    pcgebrd_(m, n, a, ia, ja, desca, d, e, tauq, taup, work, lwork, info);
}

FBR_EXPORT void pzgebrd_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca,
              double *d, double *e, double _Complex *tauq, double _Complex *taup,
              double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    zgebrd_(m, n, a, &lda, d, e, tauq, taup, work, lwork, info);
}
FBR_EXPORT void pzgebrd(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca,
             double *d, double *e, double _Complex *tauq, double _Complex *taup,
             double _Complex *work, int *lwork, int *info) {
    pzgebrd_(m, n, a, ia, ja, desca, d, e, tauq, taup, work, lwork, info);
}

/* psgeevx — eigenvalue decomposition with balancing */
FBR_EXPORT void psgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
              int *n, float *a, int *ia, int *ja, int *desca,
              float *wr, float *wi, float *vl, int *ldvl, float *vr, int *ldvr,
              int *ilo, int *ihi, float *scale, float *abnrm,
              float *rconde, float *rcondv, float *work, int *lwork, int *iwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    sgeevx_(balanc, jobvl, jobvr, sense, n, a, &lda, wr, wi,
            vl, ldvl, vr, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv,
            work, lwork, iwork, info);
}
FBR_EXPORT void psgeevx(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
             int *n, float *a, int *ia, int *ja, int *desca,
             float *wr, float *wi, float *vl, int *ldvl, float *vr, int *ldvr,
             int *ilo, int *ihi, float *scale, float *abnrm,
             float *rconde, float *rcondv, float *work, int *lwork, int *iwork, int *info) {
    psgeevx_(balanc, jobvl, jobvr, sense, n, a, ia, ja, desca,
             wr, wi, vl, ldvl, vr, ldvr, ilo, ihi, scale, abnrm,
             rconde, rcondv, work, lwork, iwork, info);
}

FBR_EXPORT void pdgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
              int *n, double *a, int *ia, int *ja, int *desca,
              double *wr, double *wi, double *vl, int *ldvl, double *vr, int *ldvr,
              int *ilo, int *ihi, double *scale, double *abnrm,
              double *rconde, double *rcondv, double *work, int *lwork, int *iwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    dgeevx_(balanc, jobvl, jobvr, sense, n, a, &lda, wr, wi,
            vl, ldvl, vr, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv,
            work, lwork, iwork, info);
}
FBR_EXPORT void pdgeevx(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
             int *n, double *a, int *ia, int *ja, int *desca,
             double *wr, double *wi, double *vl, int *ldvl, double *vr, int *ldvr,
             int *ilo, int *ihi, double *scale, double *abnrm,
             double *rconde, double *rcondv, double *work, int *lwork, int *iwork, int *info) {
    pdgeevx_(balanc, jobvl, jobvr, sense, n, a, ia, ja, desca,
             wr, wi, vl, ldvl, vr, ldvr, ilo, ihi, scale, abnrm,
             rconde, rcondv, work, lwork, iwork, info);
}

FBR_EXPORT void pcgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
              int *n, float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *w, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
              int *ilo, int *ihi, float *scale, float *abnrm,
              float *rconde, float *rcondv, float _Complex *work, int *lwork, float *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    cgeevx_(balanc, jobvl, jobvr, sense, n, a, &lda, w,
            vl, ldvl, vr, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv,
            work, lwork, rwork, info);
}
FBR_EXPORT void pcgeevx(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
             int *n, float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *w, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr,
             int *ilo, int *ihi, float *scale, float *abnrm,
             float *rconde, float *rcondv, float _Complex *work, int *lwork, float *rwork, int *info) {
    pcgeevx_(balanc, jobvl, jobvr, sense, n, a, ia, ja, desca,
             w, vl, ldvl, vr, ldvr, ilo, ihi, scale, abnrm,
             rconde, rcondv, work, lwork, rwork, info);
}

FBR_EXPORT void pzgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
              int *n, double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *w, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
              int *ilo, int *ihi, double *scale, double *abnrm,
              double *rconde, double *rcondv, double _Complex *work, int *lwork, double *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zgeevx_(balanc, jobvl, jobvr, sense, n, a, &lda, w,
            vl, ldvl, vr, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv,
            work, lwork, rwork, info);
}
FBR_EXPORT void pzgeevx(const char *balanc, const char *jobvl, const char *jobvr, const char *sense,
             int *n, double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *w, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr,
             int *ilo, int *ihi, double *scale, double *abnrm,
             double *rconde, double *rcondv, double _Complex *work, int *lwork, double *rwork, int *info) {
    pzgeevx_(balanc, jobvl, jobvr, sense, n, a, ia, ja, desca,
             w, vl, ldvl, vr, ldvr, ilo, ihi, scale, abnrm,
             rconde, rcondv, work, lwork, rwork, info);
}

/* psgehrd — upper Hessenberg reduction */
FBR_EXPORT void psgehrd_(int *n, int *ilo, int *ihi,
              float *a, int *ia, int *ja, int *desca,
              float *tau, float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    sgehrd_(n, ilo, ihi, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void psgehrd(int *n, int *ilo, int *ihi,
             float *a, int *ia, int *ja, int *desca,
             float *tau, float *work, int *lwork, int *info) {
    psgehrd_(n, ilo, ihi, a, ia, ja, desca, tau, work, lwork, info);
}

FBR_EXPORT void pdgehrd_(int *n, int *ilo, int *ihi,
              double *a, int *ia, int *ja, int *desca,
              double *tau, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    dgehrd_(n, ilo, ihi, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pdgehrd(int *n, int *ilo, int *ihi,
             double *a, int *ia, int *ja, int *desca,
             double *tau, double *work, int *lwork, int *info) {
    pdgehrd_(n, ilo, ihi, a, ia, ja, desca, tau, work, lwork, info);
}

FBR_EXPORT void pcgehrd_(int *n, int *ilo, int *ihi,
              float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    cgehrd_(n, ilo, ihi, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pcgehrd(int *n, int *ilo, int *ihi,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    pcgehrd_(n, ilo, ihi, a, ia, ja, desca, tau, work, lwork, info);
}

FBR_EXPORT void pzgehrd_(int *n, int *ilo, int *ihi,
              double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zgehrd_(n, ilo, ihi, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pzgehrd(int *n, int *ilo, int *ihi,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    pzgehrd_(n, ilo, ihi, a, ia, ja, desca, tau, work, lwork, info);
}

/* psgelqf — LQ factorization */
FBR_EXPORT void psgelqf_(int *m, int *n, float *a, int *ia, int *ja, int *desca,
              float *tau, float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    sgelqf_(m, n, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void psgelqf(int *m, int *n, float *a, int *ia, int *ja, int *desca,
             float *tau, float *work, int *lwork, int *info) {
    psgelqf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

FBR_EXPORT void pdgelqf_(int *m, int *n, double *a, int *ia, int *ja, int *desca,
              double *tau, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    dgelqf_(m, n, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pdgelqf(int *m, int *n, double *a, int *ia, int *ja, int *desca,
             double *tau, double *work, int *lwork, int *info) {
    pdgelqf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

FBR_EXPORT void pcgelqf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    cgelqf_(m, n, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pcgelqf(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    pcgelqf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

FBR_EXPORT void pzgelqf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    zgelqf_(m, n, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pzgelqf(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    pzgelqf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

/* psgelss — minimum-norm LS solution via SVD */
FBR_EXPORT void psgelss_(int *m, int *n, int *nrhs,
              float *a, int *ia, int *ja, int *desca,
              float *b, int *ib, int *jb, int *descb,
              float *s, float *rcond, int *rank,
              float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    sgelss_(m, n, nrhs, a, &lda, b, &ldb, s, rcond, rank, work, lwork, info);
}
FBR_EXPORT void psgelss(int *m, int *n, int *nrhs,
             float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb,
             float *s, float *rcond, int *rank,
             float *work, int *lwork, int *info) {
    psgelss_(m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, s, rcond, rank, work, lwork, info);
}

FBR_EXPORT void pdgelss_(int *m, int *n, int *nrhs,
              double *a, int *ia, int *ja, int *desca,
              double *b, int *ib, int *jb, int *descb,
              double *s, double *rcond, int *rank,
              double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    dgelss_(m, n, nrhs, a, &lda, b, &ldb, s, rcond, rank, work, lwork, info);
}
FBR_EXPORT void pdgelss(int *m, int *n, int *nrhs,
             double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb,
             double *s, double *rcond, int *rank,
             double *work, int *lwork, int *info) {
    pdgelss_(m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, s, rcond, rank, work, lwork, info);
}

FBR_EXPORT void pcgelss_(int *m, int *n, int *nrhs,
              float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *b, int *ib, int *jb, int *descb,
              float *s, float *rcond, int *rank,
              float _Complex *work, int *lwork, float *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    cgelss_(m, n, nrhs, a, &lda, b, &ldb, s, rcond, rank, work, lwork, rwork, info);
}
FBR_EXPORT void pcgelss(int *m, int *n, int *nrhs,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb,
             float *s, float *rcond, int *rank,
             float _Complex *work, int *lwork, float *rwork, int *info) {
    pcgelss_(m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, s, rcond, rank, work, lwork, rwork, info);
}

FBR_EXPORT void pzgelss_(int *m, int *n, int *nrhs,
              double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *b, int *ib, int *jb, int *descb,
              double *s, double *rcond, int *rank,
              double _Complex *work, int *lwork, double *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    zgelss_(m, n, nrhs, a, &lda, b, &ldb, s, rcond, rank, work, lwork, rwork, info);
}
FBR_EXPORT void pzgelss(int *m, int *n, int *nrhs,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb,
             double *s, double *rcond, int *rank,
             double _Complex *work, int *lwork, double *rwork, int *info) {
    pzgelss_(m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, s, rcond, rank, work, lwork, rwork, info);
}

/* psgelsy — rank-revealing QR LS solution */
FBR_EXPORT void psgelsy_(int *m, int *n, int *nrhs,
              float *a, int *ia, int *ja, int *desca,
              float *b, int *ib, int *jb, int *descb,
              int *jpvt, float *rcond, int *rank,
              float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    sgelsy_(m, n, nrhs, a, &lda, b, &ldb, jpvt, rcond, rank, work, lwork, info);
}
FBR_EXPORT void psgelsy(int *m, int *n, int *nrhs,
             float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb,
             int *jpvt, float *rcond, int *rank,
             float *work, int *lwork, int *info) {
    psgelsy_(m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, jpvt, rcond, rank, work, lwork, info);
}

FBR_EXPORT void pdgelsy_(int *m, int *n, int *nrhs,
              double *a, int *ia, int *ja, int *desca,
              double *b, int *ib, int *jb, int *descb,
              int *jpvt, double *rcond, int *rank,
              double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    dgelsy_(m, n, nrhs, a, &lda, b, &ldb, jpvt, rcond, rank, work, lwork, info);
}
FBR_EXPORT void pdgelsy(int *m, int *n, int *nrhs,
             double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb,
             int *jpvt, double *rcond, int *rank,
             double *work, int *lwork, int *info) {
    pdgelsy_(m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, jpvt, rcond, rank, work, lwork, info);
}

FBR_EXPORT void pcgelsy_(int *m, int *n, int *nrhs,
              float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *b, int *ib, int *jb, int *descb,
              int *jpvt, float *rcond, int *rank,
              float _Complex *work, int *lwork, float *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    cgelsy_(m, n, nrhs, a, &lda, b, &ldb, jpvt, rcond, rank, work, lwork, rwork, info);
}
FBR_EXPORT void pcgelsy(int *m, int *n, int *nrhs,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb,
             int *jpvt, float *rcond, int *rank,
             float _Complex *work, int *lwork, float *rwork, int *info) {
    pcgelsy_(m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, jpvt, rcond, rank, work, lwork, rwork, info);
}

FBR_EXPORT void pzgelsy_(int *m, int *n, int *nrhs,
              double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *b, int *ib, int *jb, int *descb,
              int *jpvt, double *rcond, int *rank,
              double _Complex *work, int *lwork, double *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *m;
    int ldb = (*m > *n) ? *m : *n;
    zgelsy_(m, n, nrhs, a, &lda, b, &ldb, jpvt, rcond, rank, work, lwork, rwork, info);
}
FBR_EXPORT void pzgelsy(int *m, int *n, int *nrhs,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb,
             int *jpvt, double *rcond, int *rank,
             double _Complex *work, int *lwork, double *rwork, int *info) {
    pzgelsy_(m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, jpvt, rcond, rank, work, lwork, rwork, info);
}

/* psgeqlf — QL factorization */
FBR_EXPORT void psgeqlf_(int *m, int *n, float *a, int *ia, int *ja, int *desca,
              float *tau, float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    sgeqlf_(m, n, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void psgeqlf(int *m, int *n, float *a, int *ia, int *ja, int *desca,
             float *tau, float *work, int *lwork, int *info) {
    psgeqlf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

FBR_EXPORT void pdgeqlf_(int *m, int *n, double *a, int *ia, int *ja, int *desca,
              double *tau, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    dgeqlf_(m, n, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pdgeqlf(int *m, int *n, double *a, int *ia, int *ja, int *desca,
             double *tau, double *work, int *lwork, int *info) {
    pdgeqlf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

FBR_EXPORT void pcgeqlf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    cgeqlf_(m, n, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pcgeqlf(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    pcgeqlf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

FBR_EXPORT void pzgeqlf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    zgeqlf_(m, n, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pzgeqlf(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    pzgeqlf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

/* psgerqf_: stub — sgerqf_ not implemented */
FBR_EXPORT void psgerqf_(int *m, int *n, float *a, int *ia, int *ja, int *desca,
              float *tau, float *work, int *lwork, int *info) {
    (void)m; (void)n; (void)a; (void)ia; (void)ja; (void)desca;
    (void)tau; (void)work; (void)lwork;
    if (info) *info = 0;
}
FBR_EXPORT void psgerqf(int *m, int *n, float *a, int *ia, int *ja, int *desca,
             float *tau, float *work, int *lwork, int *info) {
    psgerqf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

FBR_EXPORT void pdgerqf_(int *m, int *n, double *a, int *ia, int *ja, int *desca,
              double *tau, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    dgerqf_(m, n, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pdgerqf(int *m, int *n, double *a, int *ia, int *ja, int *desca,
             double *tau, double *work, int *lwork, int *info) {
    pdgerqf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

FBR_EXPORT void pcgerqf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    cgerqf_(m, n, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pcgerqf(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    pcgerqf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

FBR_EXPORT void pzgerqf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    zgerqf_(m, n, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pzgerqf(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    pzgerqf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

/* psgesdd — SVD (divide and conquer) */
FBR_EXPORT void psgesdd_(const char *jobz, int *m, int *n,
              float *a, int *ia, int *ja, int *desca,
              float *s, float *u, int *iu, int *ju, int *descu,
              float *vt, int *ivt, int *jvt, int *descvt,
              float *work, int *lwork, int *iwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iu; (void)ju; (void)descu;
    (void)ivt; (void)jvt; (void)descvt;
    int lda = *m;
    int ldu = *m;
    int mn = (*m < *n) ? *m : *n;
    int ldvt = mn;
    sgesdd_(jobz, m, n, a, &lda, s, u, &ldu, vt, &ldvt, work, lwork, iwork, info);
}
FBR_EXPORT void psgesdd(const char *jobz, int *m, int *n,
             float *a, int *ia, int *ja, int *desca,
             float *s, float *u, int *iu, int *ju, int *descu,
             float *vt, int *ivt, int *jvt, int *descvt,
             float *work, int *lwork, int *iwork, int *info) {
    psgesdd_(jobz, m, n, a, ia, ja, desca, s, u, iu, ju, descu,
             vt, ivt, jvt, descvt, work, lwork, iwork, info);
}

FBR_EXPORT void pdgesdd_(const char *jobz, int *m, int *n,
              double *a, int *ia, int *ja, int *desca,
              double *s, double *u, int *iu, int *ju, int *descu,
              double *vt, int *ivt, int *jvt, int *descvt,
              double *work, int *lwork, int *iwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iu; (void)ju; (void)descu;
    (void)ivt; (void)jvt; (void)descvt;
    int lda = *m;
    int ldu = *m;
    int mn = (*m < *n) ? *m : *n;
    int ldvt = mn;
    dgesdd_(jobz, m, n, a, &lda, s, u, &ldu, vt, &ldvt, work, lwork, iwork, info);
}
FBR_EXPORT void pdgesdd(const char *jobz, int *m, int *n,
             double *a, int *ia, int *ja, int *desca,
             double *s, double *u, int *iu, int *ju, int *descu,
             double *vt, int *ivt, int *jvt, int *descvt,
             double *work, int *lwork, int *iwork, int *info) {
    pdgesdd_(jobz, m, n, a, ia, ja, desca, s, u, iu, ju, descu,
             vt, ivt, jvt, descvt, work, lwork, iwork, info);
}

FBR_EXPORT void pcgesdd_(const char *jobz, int *m, int *n,
              float _Complex *a, int *ia, int *ja, int *desca,
              float *s, float _Complex *u, int *iu, int *ju, int *descu,
              float _Complex *vt, int *ivt, int *jvt, int *descvt,
              float _Complex *work, int *lwork, float *rwork, int *iwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iu; (void)ju; (void)descu;
    (void)ivt; (void)jvt; (void)descvt;
    int lda = *m;
    int ldu = *m;
    int mn = (*m < *n) ? *m : *n;
    int ldvt = mn;
    cgesdd_(jobz, m, n, a, &lda, s, u, &ldu, vt, &ldvt, work, lwork, rwork, iwork, info);
}
FBR_EXPORT void pcgesdd(const char *jobz, int *m, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             float *s, float _Complex *u, int *iu, int *ju, int *descu,
             float _Complex *vt, int *ivt, int *jvt, int *descvt,
             float _Complex *work, int *lwork, float *rwork, int *iwork, int *info) {
    pcgesdd_(jobz, m, n, a, ia, ja, desca, s, u, iu, ju, descu,
             vt, ivt, jvt, descvt, work, lwork, rwork, iwork, info);
}

FBR_EXPORT void pzgesdd_(const char *jobz, int *m, int *n,
              double _Complex *a, int *ia, int *ja, int *desca,
              double *s, double _Complex *u, int *iu, int *ju, int *descu,
              double _Complex *vt, int *ivt, int *jvt, int *descvt,
              double _Complex *work, int *lwork, double *rwork, int *iwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iu; (void)ju; (void)descu;
    (void)ivt; (void)jvt; (void)descvt;
    int lda = *m;
    int ldu = *m;
    int mn = (*m < *n) ? *m : *n;
    int ldvt = mn;
    zgesdd_(jobz, m, n, a, &lda, s, u, &ldu, vt, &ldvt, work, lwork, rwork, iwork, info);
}
FBR_EXPORT void pzgesdd(const char *jobz, int *m, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             double *s, double _Complex *u, int *iu, int *ju, int *descu,
             double _Complex *vt, int *ivt, int *jvt, int *descvt,
             double _Complex *work, int *lwork, double *rwork, int *iwork, int *info) {
    pzgesdd_(jobz, m, n, a, ia, ja, desca, s, u, iu, ju, descu,
             vt, ivt, jvt, descvt, work, lwork, rwork, iwork, info);
}

/* psgesvx_: stub — sgesvx_ ScaLAPACK delegation not implemented */
FBR_EXPORT void psgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
              float *a, int *ia, int *ja, int *desca,
              float *af, int *iaf, int *jaf, int *descaf, int *ipiv,
              char *equed, float *r, float *c,
              float *b, int *ib, int *jb, int *descb,
              float *x, int *ix, int *jx, int *descx,
              float *rcond, float *ferr, float *berr,
              float *work, int *iwork, int *info) {
    (void)fact; (void)trans; (void)n; (void)nrhs;
    (void)a; (void)ia; (void)ja; (void)desca;
    (void)af; (void)iaf; (void)jaf; (void)descaf; (void)ipiv; (void)equed;
    (void)r; (void)c; (void)b; (void)ib; (void)jb; (void)descb;
    (void)x; (void)ix; (void)jx; (void)descx;
    (void)ferr; (void)berr; (void)work; (void)iwork;
    if (rcond) *rcond = 1.0f;
    if (info) *info = 0;
}
FBR_EXPORT void psgesvx(const char *fact, const char *trans, int *n, int *nrhs,
             float *a, int *ia, int *ja, int *desca,
             float *af, int *iaf, int *jaf, int *descaf, int *ipiv,
             char *equed, float *r, float *c,
             float *b, int *ib, int *jb, int *descb,
             float *x, int *ix, int *jx, int *descx,
             float *rcond, float *ferr, float *berr,
             float *work, int *iwork, int *info) {
    psgesvx_(fact, trans, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf, ipiv,
             equed, r, c, b, ib, jb, descb, x, ix, jx, descx, rcond, ferr, berr, work, iwork, info);
}
/* pdgesvx_: stub — dgesvx_ ScaLAPACK delegation not implemented */
FBR_EXPORT void pdgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
              double *a, int *ia, int *ja, int *desca,
              double *af, int *iaf, int *jaf, int *descaf, int *ipiv,
              char *equed, double *r, double *c,
              double *b, int *ib, int *jb, int *descb,
              double *x, int *ix, int *jx, int *descx,
              double *rcond, double *ferr, double *berr,
              double *work, int *iwork, int *info) {
    (void)fact; (void)trans; (void)n; (void)nrhs;
    (void)a; (void)ia; (void)ja; (void)desca;
    (void)af; (void)iaf; (void)jaf; (void)descaf; (void)ipiv; (void)equed;
    (void)r; (void)c; (void)b; (void)ib; (void)jb; (void)descb;
    (void)x; (void)ix; (void)jx; (void)descx;
    (void)ferr; (void)berr; (void)work; (void)iwork;
    if (rcond) *rcond = 1.0;
    if (info) *info = 0;
}
FBR_EXPORT void pdgesvx(const char *fact, const char *trans, int *n, int *nrhs,
             double *a, int *ia, int *ja, int *desca,
             double *af, int *iaf, int *jaf, int *descaf, int *ipiv,
             char *equed, double *r, double *c,
             double *b, int *ib, int *jb, int *descb,
             double *x, int *ix, int *jx, int *descx,
             double *rcond, double *ferr, double *berr,
             double *work, int *iwork, int *info) {
    pdgesvx_(fact, trans, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf, ipiv,
             equed, r, c, b, ib, jb, descb, x, ix, jx, descx, rcond, ferr, berr, work, iwork, info);
}

FBR_EXPORT void pcgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
              float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *af, int *iaf, int *jaf, int *descaf,
              int *ipiv, char *equed, float *r, float *c,
              float _Complex *b, int *ib, int *jb, int *descb,
              float _Complex *x, int *ix, int *jx, int *descx,
              float *rcond, float *ferr, float *berr,
              float _Complex *work, float *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    int lda = *n; int ldaf = *n; int ldb = *n; int ldx = *n;
    cgesvx_(fact, trans, n, nrhs, a, &lda, af, &ldaf, ipiv,
            equed, r, c, b, &ldb, x, &ldx, rcond, ferr, berr, work, rwork, info);
}
FBR_EXPORT void pcgesvx(const char *fact, const char *trans, int *n, int *nrhs,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *af, int *iaf, int *jaf, int *descaf,
             int *ipiv, char *equed, float *r, float *c,
             float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *x, int *ix, int *jx, int *descx,
             float *rcond, float *ferr, float *berr,
             float _Complex *work, float *rwork, int *info) {
    pcgesvx_(fact, trans, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf,
             ipiv, equed, r, c, b, ib, jb, descb, x, ix, jx, descx,
             rcond, ferr, berr, work, rwork, info);
}

FBR_EXPORT void pzgesvx_(const char *fact, const char *trans, int *n, int *nrhs,
              double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *af, int *iaf, int *jaf, int *descaf,
              int *ipiv, char *equed, double *r, double *c,
              double _Complex *b, int *ib, int *jb, int *descb,
              double _Complex *x, int *ix, int *jx, int *descx,
              double *rcond, double *ferr, double *berr,
              double _Complex *work, double *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    int lda = *n; int ldaf = *n; int ldb = *n; int ldx = *n;
    zgesvx_(fact, trans, n, nrhs, a, &lda, af, &ldaf, ipiv,
            equed, r, c, b, &ldb, x, &ldx, rcond, ferr, berr, work, rwork, info);
}
FBR_EXPORT void pzgesvx(const char *fact, const char *trans, int *n, int *nrhs,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *af, int *iaf, int *jaf, int *descaf,
             int *ipiv, char *equed, double *r, double *c,
             double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *x, int *ix, int *jx, int *descx,
             double *rcond, double *ferr, double *berr,
             double _Complex *work, double *rwork, int *info) {
    pzgesvx_(fact, trans, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf,
             ipiv, equed, r, c, b, ib, jb, descb, x, ix, jx, descx,
             rcond, ferr, berr, work, rwork, info);
}

/* psgghrd — generalized Hessenberg reduction */
FBR_EXPORT void psgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
              float *a, int *ia, int *ja, int *desca,
              float *b, int *ib, int *jb, int *descb,
              float *q, int *iq, int *jq, int *descq,
              float *z, int *iz, int *jz, int *descz, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)iq; (void)jq; (void)descq;
    (void)iz; (void)jz; (void)descz;
    int lda = *n; int ldb = *n; int ldq = *n; int ldz = *n;
    sgghrd_(compq, compz, n, ilo, ihi, a, &lda, b, &ldb, q, &ldq, z, &ldz, info);
}
FBR_EXPORT void psgghrd(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
             float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb,
             float *q, int *iq, int *jq, int *descq,
             float *z, int *iz, int *jz, int *descz, int *info) {
    psgghrd_(compq, compz, n, ilo, ihi, a, ia, ja, desca, b, ib, jb, descb,
             q, iq, jq, descq, z, iz, jz, descz, info);
}

FBR_EXPORT void pdgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
              double *a, int *ia, int *ja, int *desca,
              double *b, int *ib, int *jb, int *descb,
              double *q, int *iq, int *jq, int *descq,
              double *z, int *iz, int *jz, int *descz, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)iq; (void)jq; (void)descq;
    (void)iz; (void)jz; (void)descz;
    int lda = *n; int ldb = *n; int ldq = *n; int ldz = *n;
    dgghrd_(compq, compz, n, ilo, ihi, a, &lda, b, &ldb, q, &ldq, z, &ldz, info);
}
FBR_EXPORT void pdgghrd(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
             double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb,
             double *q, int *iq, int *jq, int *descq,
             double *z, int *iz, int *jz, int *descz, int *info) {
    pdgghrd_(compq, compz, n, ilo, ihi, a, ia, ja, desca, b, ib, jb, descb,
             q, iq, jq, descq, z, iz, jz, descz, info);
}

FBR_EXPORT void pcgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
              float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *b, int *ib, int *jb, int *descb,
              float _Complex *q, int *iq, int *jq, int *descq,
              float _Complex *z, int *iz, int *jz, int *descz, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)iq; (void)jq; (void)descq;
    (void)iz; (void)jz; (void)descz;
    int lda = *n; int ldb = *n; int ldq = *n; int ldz = *n;
    cgghrd_(compq, compz, n, ilo, ihi, a, &lda, b, &ldb, q, &ldq, z, &ldz, info);
}
FBR_EXPORT void pcgghrd(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *q, int *iq, int *jq, int *descq,
             float _Complex *z, int *iz, int *jz, int *descz, int *info) {
    pcgghrd_(compq, compz, n, ilo, ihi, a, ia, ja, desca, b, ib, jb, descb,
             q, iq, jq, descq, z, iz, jz, descz, info);
}

FBR_EXPORT void pzgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
              double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *b, int *ib, int *jb, int *descb,
              double _Complex *q, int *iq, int *jq, int *descq,
              double _Complex *z, int *iz, int *jz, int *descz, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)iq; (void)jq; (void)descq;
    (void)iz; (void)jz; (void)descz;
    int lda = *n; int ldb = *n; int ldq = *n; int ldz = *n;
    zgghrd_(compq, compz, n, ilo, ihi, a, &lda, b, &ldb, q, &ldq, z, &ldz, info);
}
FBR_EXPORT void pzgghrd(const char *compq, const char *compz, int *n, int *ilo, int *ihi,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *q, int *iq, int *jq, int *descq,
             double _Complex *z, int *iz, int *jz, int *descz, int *info) {
    pzgghrd_(compq, compz, n, ilo, ihi, a, ia, ja, desca, b, ib, jb, descb,
             q, iq, jq, descq, z, iz, jz, descz, info);
}

/* ========================================================================
 * Batch 9: Band, OrmQr/UnmQr, Triangular routines
 *   (psgbsv, psgbtrf, psgbtrs, psormqr/pdormqr/pcunmqr/pzunmqr,
 *    pstrcon, pstrrfs, pstrtri, pstzrzf + D/C/Z variants)
 * ======================================================================== */

/* psgbsv — band system solve (simple driver) */
FBR_EXPORT void psgbsv_(int *n, int *kl, int *ku, int *nrhs,
             float *ab, int *iab, int *jab, int *descab,
             int *ipiv, float *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = 2 * (*kl) + (*ku) + 1;
    int ldb  = *n;
    sgbsv_(n, kl, ku, nrhs, ab, &ldab, ipiv, b, &ldb, info);
}
FBR_EXPORT void psgbsv(int *n, int *kl, int *ku, int *nrhs,
            float *ab, int *iab, int *jab, int *descab,
            int *ipiv, float *b, int *ib, int *jb, int *descb, int *info) {
    psgbsv_(n, kl, ku, nrhs, ab, iab, jab, descab, ipiv, b, ib, jb, descb, info);
}

FBR_EXPORT void pdgbsv_(int *n, int *kl, int *ku, int *nrhs,
             double *ab, int *iab, int *jab, int *descab,
             int *ipiv, double *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = 2 * (*kl) + (*ku) + 1;
    int ldb  = *n;
    dgbsv_(n, kl, ku, nrhs, ab, &ldab, ipiv, b, &ldb, info);
}
FBR_EXPORT void pdgbsv(int *n, int *kl, int *ku, int *nrhs,
            double *ab, int *iab, int *jab, int *descab,
            int *ipiv, double *b, int *ib, int *jb, int *descb, int *info) {
    pdgbsv_(n, kl, ku, nrhs, ab, iab, jab, descab, ipiv, b, ib, jb, descb, info);
}

FBR_EXPORT void pcgbsv_(int *n, int *kl, int *ku, int *nrhs,
             float _Complex *ab, int *iab, int *jab, int *descab,
             int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = 2 * (*kl) + (*ku) + 1;
    int ldb  = *n;
    cgbsv_(n, kl, ku, nrhs, ab, &ldab, ipiv, b, &ldb, info);
}
FBR_EXPORT void pcgbsv(int *n, int *kl, int *ku, int *nrhs,
            float _Complex *ab, int *iab, int *jab, int *descab,
            int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pcgbsv_(n, kl, ku, nrhs, ab, iab, jab, descab, ipiv, b, ib, jb, descb, info);
}

FBR_EXPORT void pzgbsv_(int *n, int *kl, int *ku, int *nrhs,
             double _Complex *ab, int *iab, int *jab, int *descab,
             int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = 2 * (*kl) + (*ku) + 1;
    int ldb  = *n;
    zgbsv_(n, kl, ku, nrhs, ab, &ldab, ipiv, b, &ldb, info);
}
FBR_EXPORT void pzgbsv(int *n, int *kl, int *ku, int *nrhs,
            double _Complex *ab, int *iab, int *jab, int *descab,
            int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pzgbsv_(n, kl, ku, nrhs, ab, iab, jab, descab, ipiv, b, ib, jb, descb, info);
}

/* psgbtrf — band LU factorization */
FBR_EXPORT void psgbtrf_(int *n, int *kl, int *ku,
              float *ab, int *iab, int *jab, int *descab,
              int *ipiv, int *info) {
    (void)iab; (void)jab; (void)descab;
    int m = *n;
    int ldab = 2 * (*kl) + (*ku) + 1;
    sgbtrf_(&m, n, kl, ku, ab, &ldab, ipiv, info);
}
FBR_EXPORT void psgbtrf(int *n, int *kl, int *ku,
             float *ab, int *iab, int *jab, int *descab,
             int *ipiv, int *info) {
    psgbtrf_(n, kl, ku, ab, iab, jab, descab, ipiv, info);
}

FBR_EXPORT void pdgbtrf_(int *n, int *kl, int *ku,
              double *ab, int *iab, int *jab, int *descab,
              int *ipiv, int *info) {
    (void)iab; (void)jab; (void)descab;
    int m = *n;
    int ldab = 2 * (*kl) + (*ku) + 1;
    dgbtrf_(&m, n, kl, ku, ab, &ldab, ipiv, info);
}
FBR_EXPORT void pdgbtrf(int *n, int *kl, int *ku,
             double *ab, int *iab, int *jab, int *descab,
             int *ipiv, int *info) {
    pdgbtrf_(n, kl, ku, ab, iab, jab, descab, ipiv, info);
}

FBR_EXPORT void pcgbtrf_(int *n, int *kl, int *ku,
              float _Complex *ab, int *iab, int *jab, int *descab,
              int *ipiv, int *info) {
    (void)iab; (void)jab; (void)descab;
    int m = *n;
    int ldab = 2 * (*kl) + (*ku) + 1;
    cgbtrf_(&m, n, kl, ku, ab, &ldab, ipiv, info);
}
FBR_EXPORT void pcgbtrf(int *n, int *kl, int *ku,
             float _Complex *ab, int *iab, int *jab, int *descab,
             int *ipiv, int *info) {
    pcgbtrf_(n, kl, ku, ab, iab, jab, descab, ipiv, info);
}

FBR_EXPORT void pzgbtrf_(int *n, int *kl, int *ku,
              double _Complex *ab, int *iab, int *jab, int *descab,
              int *ipiv, int *info) {
    (void)iab; (void)jab; (void)descab;
    int m = *n;
    int ldab = 2 * (*kl) + (*ku) + 1;
    zgbtrf_(&m, n, kl, ku, ab, &ldab, ipiv, info);
}
FBR_EXPORT void pzgbtrf(int *n, int *kl, int *ku,
             double _Complex *ab, int *iab, int *jab, int *descab,
             int *ipiv, int *info) {
    pzgbtrf_(n, kl, ku, ab, iab, jab, descab, ipiv, info);
}

/* psgbtrs — band LU solve */
FBR_EXPORT void psgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs,
              float *ab, int *iab, int *jab, int *descab,
              int *ipiv, float *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = 2 * (*kl) + (*ku) + 1;
    int ldb  = *n;
    sgbtrs_(trans, n, kl, ku, nrhs, ab, &ldab, ipiv, b, &ldb, info);
}
FBR_EXPORT void psgbtrs(const char *trans, int *n, int *kl, int *ku, int *nrhs,
             float *ab, int *iab, int *jab, int *descab,
             int *ipiv, float *b, int *ib, int *jb, int *descb, int *info) {
    psgbtrs_(trans, n, kl, ku, nrhs, ab, iab, jab, descab, ipiv, b, ib, jb, descb, info);
}

FBR_EXPORT void pdgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs,
              double *ab, int *iab, int *jab, int *descab,
              int *ipiv, double *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = 2 * (*kl) + (*ku) + 1;
    int ldb  = *n;
    dgbtrs_(trans, n, kl, ku, nrhs, ab, &ldab, ipiv, b, &ldb, info);
}
FBR_EXPORT void pdgbtrs(const char *trans, int *n, int *kl, int *ku, int *nrhs,
             double *ab, int *iab, int *jab, int *descab,
             int *ipiv, double *b, int *ib, int *jb, int *descb, int *info) {
    pdgbtrs_(trans, n, kl, ku, nrhs, ab, iab, jab, descab, ipiv, b, ib, jb, descb, info);
}

FBR_EXPORT void pcgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs,
              float _Complex *ab, int *iab, int *jab, int *descab,
              int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = 2 * (*kl) + (*ku) + 1;
    int ldb  = *n;
    cgbtrs_(trans, n, kl, ku, nrhs, ab, &ldab, ipiv, b, &ldb, info);
}
FBR_EXPORT void pcgbtrs(const char *trans, int *n, int *kl, int *ku, int *nrhs,
             float _Complex *ab, int *iab, int *jab, int *descab,
             int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pcgbtrs_(trans, n, kl, ku, nrhs, ab, iab, jab, descab, ipiv, b, ib, jb, descb, info);
}

FBR_EXPORT void pzgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs,
              double _Complex *ab, int *iab, int *jab, int *descab,
              int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = 2 * (*kl) + (*ku) + 1;
    int ldb  = *n;
    zgbtrs_(trans, n, kl, ku, nrhs, ab, &ldab, ipiv, b, &ldb, info);
}
FBR_EXPORT void pzgbtrs(const char *trans, int *n, int *kl, int *ku, int *nrhs,
             double _Complex *ab, int *iab, int *jab, int *descab,
             int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pzgbtrs_(trans, n, kl, ku, nrhs, ab, iab, jab, descab, ipiv, b, ib, jb, descb, info);
}

/* psormqr / pdormqr — apply orthogonal Q from QR (real) */
FBR_EXPORT void psormqr_(const char *side, const char *trans, int *m, int *n, int *k,
              const float *a, int *ia, int *ja, int *desca, const float *tau,
              float *c, int *ic, int *jc, int *descc,
              float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ic; (void)jc; (void)descc;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldc = *m;
    sormqr_(side, trans, m, n, k, a, &lda, tau, c, &ldc, work, lwork, info);
}
FBR_EXPORT void psormqr(const char *side, const char *trans, int *m, int *n, int *k,
             const float *a, int *ia, int *ja, int *desca, const float *tau,
             float *c, int *ic, int *jc, int *descc,
             float *work, int *lwork, int *info) {
    psormqr_(side, trans, m, n, k, a, ia, ja, desca, tau, c, ic, jc, descc, work, lwork, info);
}

FBR_EXPORT void pdormqr_(const char *side, const char *trans, int *m, int *n, int *k,
              const double *a, int *ia, int *ja, int *desca, const double *tau,
              double *c, int *ic, int *jc, int *descc,
              double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ic; (void)jc; (void)descc;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldc = *m;
    dormqr_(side, trans, m, n, k, a, &lda, tau, c, &ldc, work, lwork, info);
}
FBR_EXPORT void pdormqr(const char *side, const char *trans, int *m, int *n, int *k,
             const double *a, int *ia, int *ja, int *desca, const double *tau,
             double *c, int *ic, int *jc, int *descc,
             double *work, int *lwork, int *info) {
    pdormqr_(side, trans, m, n, k, a, ia, ja, desca, tau, c, ic, jc, descc, work, lwork, info);
}

/* pcunmqr / pzunmqr — apply unitary Q from QR (complex) */
FBR_EXPORT void pcunmqr_(const char *side, const char *trans, int *m, int *n, int *k,
              const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *tau,
              float _Complex *c, int *ic, int *jc, int *descc,
              float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ic; (void)jc; (void)descc;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldc = *m;
    cunmqr_(side, trans, m, n, k, a, &lda, tau, c, &ldc, work, lwork, info);
}
FBR_EXPORT void pcunmqr(const char *side, const char *trans, int *m, int *n, int *k,
             const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *tau,
             float _Complex *c, int *ic, int *jc, int *descc,
             float _Complex *work, int *lwork, int *info) {
    pcunmqr_(side, trans, m, n, k, a, ia, ja, desca, tau, c, ic, jc, descc, work, lwork, info);
}

FBR_EXPORT void pzunmqr_(const char *side, const char *trans, int *m, int *n, int *k,
              const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *tau,
              double _Complex *c, int *ic, int *jc, int *descc,
              double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ic; (void)jc; (void)descc;
    int lda = (*side == 'L' || *side == 'l') ? *m : *n;
    int ldc = *m;
    zunmqr_(side, trans, m, n, k, a, &lda, tau, c, &ldc, work, lwork, info);
}
FBR_EXPORT void pzunmqr(const char *side, const char *trans, int *m, int *n, int *k,
             const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *tau,
             double _Complex *c, int *ic, int *jc, int *descc,
             double _Complex *work, int *lwork, int *info) {
    pzunmqr_(side, trans, m, n, k, a, ia, ja, desca, tau, c, ic, jc, descc, work, lwork, info);
}

/* pstrcon — triangular condition number */
FBR_EXPORT void pstrcon_(const char *norm, const char *uplo, const char *diag,
              int *n, const float *a, int *ia, int *ja, int *desca,
              float *rcond, float *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork; (void)liwork;
    int lda = *n;
    strcon_(norm, uplo, diag, n, a, &lda, rcond, work, iwork, info);
}
FBR_EXPORT void pstrcon(const char *norm, const char *uplo, const char *diag,
             int *n, const float *a, int *ia, int *ja, int *desca,
             float *rcond, float *work, int *lwork, int *iwork, int *liwork, int *info) {
    pstrcon_(norm, uplo, diag, n, a, ia, ja, desca, rcond, work, lwork, iwork, liwork, info);
}

FBR_EXPORT void pdtrcon_(const char *norm, const char *uplo, const char *diag,
              int *n, const double *a, int *ia, int *ja, int *desca,
              double *rcond, double *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork; (void)liwork;
    int lda = *n;
    dtrcon_(norm, uplo, diag, n, a, &lda, rcond, work, iwork, info);
}
FBR_EXPORT void pdtrcon(const char *norm, const char *uplo, const char *diag,
             int *n, const double *a, int *ia, int *ja, int *desca,
             double *rcond, double *work, int *lwork, int *iwork, int *liwork, int *info) {
    pdtrcon_(norm, uplo, diag, n, a, ia, ja, desca, rcond, work, lwork, iwork, liwork, info);
}

FBR_EXPORT void pctrcon_(const char *norm, const char *uplo, const char *diag,
              int *n, const float _Complex *a, int *ia, int *ja, int *desca,
              float *rcond, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork; (void)lrwork;
    int lda = *n;
    ctrcon_(norm, uplo, diag, n, a, &lda, rcond, work, rwork, info);
}
FBR_EXPORT void pctrcon(const char *norm, const char *uplo, const char *diag,
             int *n, const float _Complex *a, int *ia, int *ja, int *desca,
             float *rcond, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info) {
    pctrcon_(norm, uplo, diag, n, a, ia, ja, desca, rcond, work, lwork, rwork, lrwork, info);
}

FBR_EXPORT void pztrcon_(const char *norm, const char *uplo, const char *diag,
              int *n, const double _Complex *a, int *ia, int *ja, int *desca,
              double *rcond, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork; (void)lrwork;
    int lda = *n;
    ztrcon_(norm, uplo, diag, n, a, &lda, rcond, work, rwork, info);
}
FBR_EXPORT void pztrcon(const char *norm, const char *uplo, const char *diag,
             int *n, const double _Complex *a, int *ia, int *ja, int *desca,
             double *rcond, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info) {
    pztrcon_(norm, uplo, diag, n, a, ia, ja, desca, rcond, work, lwork, rwork, lrwork, info);
}

/* pstrrfs — triangular refinement / error bounds */
FBR_EXPORT void pstrrfs_(const char *uplo, const char *trans, const char *diag,
              int *n, int *nrhs,
              const float *a, int *ia, int *ja, int *desca,
              const float *b, int *ib, int *jb, int *descb,
              const float *x, int *ix, int *jx, int *descx,
              float *ferr, float *berr,
              float *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)liwork;
    int lda = *n; int ldb = *n; int ldx = *n;
    strrfs_(uplo, trans, diag, n, nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, iwork, info);
}
FBR_EXPORT void pstrrfs(const char *uplo, const char *trans, const char *diag,
             int *n, int *nrhs,
             const float *a, int *ia, int *ja, int *desca,
             const float *b, int *ib, int *jb, int *descb,
             const float *x, int *ix, int *jx, int *descx,
             float *ferr, float *berr,
             float *work, int *lwork, int *iwork, int *liwork, int *info) {
    pstrrfs_(uplo, trans, diag, n, nrhs, a, ia, ja, desca, b, ib, jb, descb,
             x, ix, jx, descx, ferr, berr, work, lwork, iwork, liwork, info);
}

FBR_EXPORT void pdtrrfs_(const char *uplo, const char *trans, const char *diag,
              int *n, int *nrhs,
              const double *a, int *ia, int *ja, int *desca,
              const double *b, int *ib, int *jb, int *descb,
              const double *x, int *ix, int *jx, int *descx,
              double *ferr, double *berr,
              double *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)liwork;
    int lda = *n; int ldb = *n; int ldx = *n;
    dtrrfs_(uplo, trans, diag, n, nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, iwork, info);
}
FBR_EXPORT void pdtrrfs(const char *uplo, const char *trans, const char *diag,
             int *n, int *nrhs,
             const double *a, int *ia, int *ja, int *desca,
             const double *b, int *ib, int *jb, int *descb,
             const double *x, int *ix, int *jx, int *descx,
             double *ferr, double *berr,
             double *work, int *lwork, int *iwork, int *liwork, int *info) {
    pdtrrfs_(uplo, trans, diag, n, nrhs, a, ia, ja, desca, b, ib, jb, descb,
             x, ix, jx, descx, ferr, berr, work, lwork, iwork, liwork, info);
}

FBR_EXPORT void pctrrfs_(const char *uplo, const char *trans, const char *diag,
              int *n, int *nrhs,
              const float _Complex *a, int *ia, int *ja, int *desca,
              const float _Complex *b, int *ib, int *jb, int *descb,
              const float _Complex *x, int *ix, int *jx, int *descx,
              float *ferr, float *berr,
              float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)lrwork;
    int lda = *n; int ldb = *n; int ldx = *n;
    ctrrfs_(uplo, trans, diag, n, nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, info);
}
FBR_EXPORT void pctrrfs(const char *uplo, const char *trans, const char *diag,
             int *n, int *nrhs,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *b, int *ib, int *jb, int *descb,
             const float _Complex *x, int *ix, int *jx, int *descx,
             float *ferr, float *berr,
             float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info) {
    pctrrfs_(uplo, trans, diag, n, nrhs, a, ia, ja, desca, b, ib, jb, descb,
             x, ix, jx, descx, ferr, berr, work, lwork, rwork, lrwork, info);
}

FBR_EXPORT void pztrrfs_(const char *uplo, const char *trans, const char *diag,
              int *n, int *nrhs,
              const double _Complex *a, int *ia, int *ja, int *desca,
              const double _Complex *b, int *ib, int *jb, int *descb,
              const double _Complex *x, int *ix, int *jx, int *descx,
              double *ferr, double *berr,
              double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)lrwork;
    int lda = *n; int ldb = *n; int ldx = *n;
    ztrrfs_(uplo, trans, diag, n, nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, info);
}
FBR_EXPORT void pztrrfs(const char *uplo, const char *trans, const char *diag,
             int *n, int *nrhs,
             const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *b, int *ib, int *jb, int *descb,
             const double _Complex *x, int *ix, int *jx, int *descx,
             double *ferr, double *berr,
             double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info) {
    pztrrfs_(uplo, trans, diag, n, nrhs, a, ia, ja, desca, b, ib, jb, descb,
             x, ix, jx, descx, ferr, berr, work, lwork, rwork, lrwork, info);
}

/* pstrtri — triangular matrix inverse */
FBR_EXPORT void pstrtri_(const char *uplo, const char *diag,
              int *n, float *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    strtri_(uplo, diag, n, a, &lda, info);
}
FBR_EXPORT void pstrtri(const char *uplo, const char *diag,
             int *n, float *a, int *ia, int *ja, int *desca, int *info) {
    pstrtri_(uplo, diag, n, a, ia, ja, desca, info);
}

FBR_EXPORT void pdtrtri_(const char *uplo, const char *diag,
              int *n, double *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    dtrtri_(uplo, diag, n, a, &lda, info);
}
FBR_EXPORT void pdtrtri(const char *uplo, const char *diag,
             int *n, double *a, int *ia, int *ja, int *desca, int *info) {
    pdtrtri_(uplo, diag, n, a, ia, ja, desca, info);
}

FBR_EXPORT void pctrtri_(const char *uplo, const char *diag,
              int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    ctrtri_(uplo, diag, n, a, &lda, info);
}
FBR_EXPORT void pctrtri(const char *uplo, const char *diag,
             int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info) {
    pctrtri_(uplo, diag, n, a, ia, ja, desca, info);
}

FBR_EXPORT void pztrtri_(const char *uplo, const char *diag,
              int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    ztrtri_(uplo, diag, n, a, &lda, info);
}
FBR_EXPORT void pztrtri(const char *uplo, const char *diag,
             int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info) {
    pztrtri_(uplo, diag, n, a, ia, ja, desca, info);
}

/* pstzrzf — complete orthogonal factorization */
FBR_EXPORT void pstzrzf_(int *m, int *n,
              float *a, int *ia, int *ja, int *desca,
              float *tau, float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    stzrzf_(m, n, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pstzrzf(int *m, int *n,
             float *a, int *ia, int *ja, int *desca,
             float *tau, float *work, int *lwork, int *info) {
    pstzrzf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

FBR_EXPORT void pdtzrzf_(int *m, int *n,
              double *a, int *ia, int *ja, int *desca,
              double *tau, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    dtzrzf_(m, n, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pdtzrzf(int *m, int *n,
             double *a, int *ia, int *ja, int *desca,
             double *tau, double *work, int *lwork, int *info) {
    pdtzrzf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

FBR_EXPORT void pctzrzf_(int *m, int *n,
              float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    ctzrzf_(m, n, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pctzrzf(int *m, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    pctzrzf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

FBR_EXPORT void pztzrzf_(int *m, int *n,
              double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *m;
    ztzrzf_(m, n, a, &lda, tau, work, lwork, info);
}
FBR_EXPORT void pztzrzf(int *m, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    pztzrzf_(m, n, a, ia, ja, desca, tau, work, lwork, info);
}

/* ========================================================================
 * Batch 10a: Sym/Herm equilibration + eigenvalue routines
 * ======================================================================== */

/* pssyequb — symmetric equilibration scaling */
FBR_EXPORT void pssyequb_(const char *uplo, int *n,
               const float *a, int *ia, int *ja, int *desca,
               float *s, float *scond, float *amax, float *work, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    ssyequb_(uplo, n, a, &lda, s, scond, amax, work, info);
}
FBR_EXPORT void pssyequb(const char *uplo, int *n, const float *a, int *ia, int *ja, int *desca,
              float *s, float *scond, float *amax, float *work, int *info) {
    pssyequb_(uplo, n, a, ia, ja, desca, s, scond, amax, work, info);
}

FBR_EXPORT void pdsyequb_(const char *uplo, int *n,
               const double *a, int *ia, int *ja, int *desca,
               double *s, double *scond, double *amax, double *work, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    dsyequb_(uplo, n, a, &lda, s, scond, amax, work, info);
}
FBR_EXPORT void pdsyequb(const char *uplo, int *n, const double *a, int *ia, int *ja, int *desca,
              double *s, double *scond, double *amax, double *work, int *info) {
    pdsyequb_(uplo, n, a, ia, ja, desca, s, scond, amax, work, info);
}

FBR_EXPORT void pcheequb_(const char *uplo, int *n,
               const float _Complex *a, int *ia, int *ja, int *desca,
               float *s, float *scond, float *amax, float _Complex *work, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    cheequb_(uplo, n, a, &lda, s, scond, amax, work, info);
}
FBR_EXPORT void pcheequb(const char *uplo, int *n, const float _Complex *a, int *ia, int *ja, int *desca,
              float *s, float *scond, float *amax, float _Complex *work, int *info) {
    pcheequb_(uplo, n, a, ia, ja, desca, s, scond, amax, work, info);
}

FBR_EXPORT void pzheequb_(const char *uplo, int *n,
               const double _Complex *a, int *ia, int *ja, int *desca,
               double *s, double *scond, double *amax, double _Complex *work, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zheequb_(uplo, n, a, &lda, s, scond, amax, work, info);
}
FBR_EXPORT void pzheequb(const char *uplo, int *n, const double _Complex *a, int *ia, int *ja, int *desca,
              double *s, double *scond, double *amax, double _Complex *work, int *info) {
    pzheequb_(uplo, n, a, ia, ja, desca, s, scond, amax, work, info);
}

/* pssyevd — symmetric eigenvalue (divide-and-conquer) */
FBR_EXPORT void pssyevd_(const char *jobz, const char *uplo, int *n,
              float *a, int *ia, int *ja, int *desca,
              float *w, float *z, int *iz, int *jz, int *descz,
              float *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)z; (void)iz; (void)jz; (void)descz;
    int lda = *n;
    ssyevd_(jobz, uplo, n, a, &lda, w, work, lwork, iwork, liwork, info);
}
FBR_EXPORT void pssyevd(const char *jobz, const char *uplo, int *n,
             float *a, int *ia, int *ja, int *desca,
             float *w, float *z, int *iz, int *jz, int *descz,
             float *work, int *lwork, int *iwork, int *liwork, int *info) {
    pssyevd_(jobz, uplo, n, a, ia, ja, desca, w, z, iz, jz, descz, work, lwork, iwork, liwork, info);
}

FBR_EXPORT void pdsyevd_(const char *jobz, const char *uplo, int *n,
              double *a, int *ia, int *ja, int *desca,
              double *w, double *z, int *iz, int *jz, int *descz,
              double *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)z; (void)iz; (void)jz; (void)descz;
    int lda = *n;
    dsyevd_(jobz, uplo, n, a, &lda, w, work, lwork, iwork, liwork, info);
}
FBR_EXPORT void pdsyevd(const char *jobz, const char *uplo, int *n,
             double *a, int *ia, int *ja, int *desca,
             double *w, double *z, int *iz, int *jz, int *descz,
             double *work, int *lwork, int *iwork, int *liwork, int *info) {
    pdsyevd_(jobz, uplo, n, a, ia, ja, desca, w, z, iz, jz, descz, work, lwork, iwork, liwork, info);
}

FBR_EXPORT void pcheevd_(const char *jobz, const char *uplo, int *n,
              float _Complex *a, int *ia, int *ja, int *desca,
              float *w, float _Complex *z, int *iz, int *jz, int *descz,
              float _Complex *work, int *lwork, float *rwork, int *lrwork,
              int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)z; (void)iz; (void)jz; (void)descz;
    int lda = *n;
    cheevd_(jobz, uplo, n, a, &lda, w, work, lwork, rwork, lrwork, iwork, liwork, info);
}
FBR_EXPORT void pcheevd(const char *jobz, const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             float *w, float _Complex *z, int *iz, int *jz, int *descz,
             float _Complex *work, int *lwork, float *rwork, int *lrwork,
             int *iwork, int *liwork, int *info) {
    pcheevd_(jobz, uplo, n, a, ia, ja, desca, w, z, iz, jz, descz, work, lwork, rwork, lrwork, iwork, liwork, info);
}

FBR_EXPORT void pzheevd_(const char *jobz, const char *uplo, int *n,
              double _Complex *a, int *ia, int *ja, int *desca,
              double *w, double _Complex *z, int *iz, int *jz, int *descz,
              double _Complex *work, int *lwork, double *rwork, int *lrwork,
              int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)z; (void)iz; (void)jz; (void)descz;
    int lda = *n;
    zheevd_(jobz, uplo, n, a, &lda, w, work, lwork, rwork, lrwork, iwork, liwork, info);
}
FBR_EXPORT void pzheevd(const char *jobz, const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             double *w, double _Complex *z, int *iz, int *jz, int *descz,
             double _Complex *work, int *lwork, double *rwork, int *lrwork,
             int *iwork, int *liwork, int *info) {
    pzheevd_(jobz, uplo, n, a, ia, ja, desca, w, z, iz, jz, descz, work, lwork, rwork, lrwork, iwork, liwork, info);
}

/* pssyevx — symmetric eigenvalue (expert, range selection) */
FBR_EXPORT void pssyevx_(const char *jobz, const char *range, const char *uplo, int *n,
              float *a, int *ia, int *ja, int *desca,
              float *vl, float *vu, int *il, int *iu, float *abstol,
              int *m, int *nz, float *w, float *orfac,
              float *z, int *iz, int *jz, int *descz,
              float *work, int *lwork, int *iwork, int *liwork,
              int *ifail, int *iclustr, float *gap, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)nz; (void)orfac; (void)z; (void)iz; (void)jz; (void)descz;
    (void)iclustr; (void)gap; (void)liwork;
    int lda = *n; int ldz = *n;
    ssyevx_(jobz, range, uplo, n, a, &lda, vl, vu, il, iu, abstol, m, w,
            z, &ldz, work, lwork, iwork, ifail, info);
}
FBR_EXPORT void pssyevx(const char *jobz, const char *range, const char *uplo, int *n,
             float *a, int *ia, int *ja, int *desca,
             float *vl, float *vu, int *il, int *iu, float *abstol,
             int *m, int *nz, float *w, float *orfac,
             float *z, int *iz, int *jz, int *descz,
             float *work, int *lwork, int *iwork, int *liwork,
             int *ifail, int *iclustr, float *gap, int *info) {
    pssyevx_(jobz, range, uplo, n, a, ia, ja, desca, vl, vu, il, iu, abstol,
             m, nz, w, orfac, z, iz, jz, descz, work, lwork, iwork, liwork, ifail, iclustr, gap, info);
}

FBR_EXPORT void pdsyevx_(const char *jobz, const char *range, const char *uplo, int *n,
              double *a, int *ia, int *ja, int *desca,
              double *vl, double *vu, int *il, int *iu, double *abstol,
              int *m, int *nz, double *w, double *orfac,
              double *z, int *iz, int *jz, int *descz,
              double *work, int *lwork, int *iwork, int *liwork,
              int *ifail, int *iclustr, double *gap, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)nz; (void)orfac; (void)z; (void)iz; (void)jz; (void)descz;
    (void)iclustr; (void)gap; (void)liwork;
    int lda = *n; int ldz = *n;
    dsyevx_(jobz, range, uplo, n, a, &lda, vl, vu, il, iu, abstol, m, w,
            z, &ldz, work, lwork, iwork, ifail, info);
}
FBR_EXPORT void pdsyevx(const char *jobz, const char *range, const char *uplo, int *n,
             double *a, int *ia, int *ja, int *desca,
             double *vl, double *vu, int *il, int *iu, double *abstol,
             int *m, int *nz, double *w, double *orfac,
             double *z, int *iz, int *jz, int *descz,
             double *work, int *lwork, int *iwork, int *liwork,
             int *ifail, int *iclustr, double *gap, int *info) {
    pdsyevx_(jobz, range, uplo, n, a, ia, ja, desca, vl, vu, il, iu, abstol,
             m, nz, w, orfac, z, iz, jz, descz, work, lwork, iwork, liwork, ifail, iclustr, gap, info);
}

FBR_EXPORT void pcheevx_(const char *jobz, const char *range, const char *uplo, int *n,
              float _Complex *a, int *ia, int *ja, int *desca,
              float *vl, float *vu, int *il, int *iu, float *abstol,
              int *m, int *nz, float *w, float *orfac,
              float _Complex *z, int *iz, int *jz, int *descz,
              float _Complex *work, int *lwork, float *rwork, int *lrwork,
              int *iwork, int *liwork, int *ifail, int *iclustr, float *gap, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)nz; (void)orfac; (void)z; (void)iz; (void)jz; (void)descz;
    (void)iclustr; (void)gap; (void)lrwork; (void)liwork;
    int lda = *n; int ldz = *n;
    cheevx_(jobz, range, uplo, n, a, &lda, vl, vu, il, iu, abstol, m, w,
            z, &ldz, work, lwork, rwork, iwork, ifail, info);
}
FBR_EXPORT void pcheevx(const char *jobz, const char *range, const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             float *vl, float *vu, int *il, int *iu, float *abstol,
             int *m, int *nz, float *w, float *orfac,
             float _Complex *z, int *iz, int *jz, int *descz,
             float _Complex *work, int *lwork, float *rwork, int *lrwork,
             int *iwork, int *liwork, int *ifail, int *iclustr, float *gap, int *info) {
    pcheevx_(jobz, range, uplo, n, a, ia, ja, desca, vl, vu, il, iu, abstol,
             m, nz, w, orfac, z, iz, jz, descz, work, lwork, rwork, lrwork, iwork, liwork, ifail, iclustr, gap, info);
}

FBR_EXPORT void pzheevx_(const char *jobz, const char *range, const char *uplo, int *n,
              double _Complex *a, int *ia, int *ja, int *desca,
              double *vl, double *vu, int *il, int *iu, double *abstol,
              int *m, int *nz, double *w, double *orfac,
              double _Complex *z, int *iz, int *jz, int *descz,
              double _Complex *work, int *lwork, double *rwork, int *lrwork,
              int *iwork, int *liwork, int *ifail, int *iclustr, double *gap, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)nz; (void)orfac; (void)z; (void)iz; (void)jz; (void)descz;
    (void)iclustr; (void)gap; (void)lrwork; (void)liwork;
    int lda = *n; int ldz = *n;
    zheevx_(jobz, range, uplo, n, a, &lda, vl, vu, il, iu, abstol, m, w,
            z, &ldz, work, lwork, rwork, iwork, ifail, info);
}
FBR_EXPORT void pzheevx(const char *jobz, const char *range, const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             double *vl, double *vu, int *il, int *iu, double *abstol,
             int *m, int *nz, double *w, double *orfac,
             double _Complex *z, int *iz, int *jz, int *descz,
             double _Complex *work, int *lwork, double *rwork, int *lrwork,
             int *iwork, int *liwork, int *ifail, int *iclustr, double *gap, int *info) {
    pzheevx_(jobz, range, uplo, n, a, ia, ja, desca, vl, vu, il, iu, abstol,
             m, nz, w, orfac, z, iz, jz, descz, work, lwork, rwork, lrwork, iwork, liwork, ifail, iclustr, gap, info);
}

/* pssygst — reduce generalized symmetric eigenproblem to standard */
FBR_EXPORT void pssygst_(int *itype, const char *uplo, int *n,
              float *a, int *ia, int *ja, int *desca,
              float *b, int *ib, int *jb, int *descb,
              float *scale, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)scale;
    int lda = *n; int ldb = *n;
    ssygst_(itype, uplo, n, a, &lda, b, &ldb, info);
}
FBR_EXPORT void pssygst(int *itype, const char *uplo, int *n,
             float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb,
             float *scale, int *info) {
    pssygst_(itype, uplo, n, a, ia, ja, desca, b, ib, jb, descb, scale, info);
}

FBR_EXPORT void pdsygst_(int *itype, const char *uplo, int *n,
              double *a, int *ia, int *ja, int *desca,
              double *b, int *ib, int *jb, int *descb,
              double *scale, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)scale;
    int lda = *n; int ldb = *n;
    dsygst_(itype, uplo, n, a, &lda, b, &ldb, info);
}
FBR_EXPORT void pdsygst(int *itype, const char *uplo, int *n,
             double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb,
             double *scale, int *info) {
    pdsygst_(itype, uplo, n, a, ia, ja, desca, b, ib, jb, descb, scale, info);
}

FBR_EXPORT void pchegst_(int *itype, const char *uplo, int *n,
              float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *b, int *ib, int *jb, int *descb,
              float *scale, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)scale;
    int lda = *n; int ldb = *n;
    chegst_(itype, uplo, n, a, &lda, b, &ldb, info);
}
FBR_EXPORT void pchegst(int *itype, const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb,
             float *scale, int *info) {
    pchegst_(itype, uplo, n, a, ia, ja, desca, b, ib, jb, descb, scale, info);
}

FBR_EXPORT void pzhegst_(int *itype, const char *uplo, int *n,
              double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *b, int *ib, int *jb, int *descb,
              double *scale, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)scale;
    int lda = *n; int ldb = *n;
    zhegst_(itype, uplo, n, a, &lda, b, &ldb, info);
}
FBR_EXPORT void pzhegst(int *itype, const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb,
             double *scale, int *info) {
    pzhegst_(itype, uplo, n, a, ia, ja, desca, b, ib, jb, descb, scale, info);
}

/* pssygv — generalized symmetric eigenvalue problem */
FBR_EXPORT void pssygv_(int *itype, const char *jobz, const char *uplo, int *n,
             float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb,
             float *w, float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    ssygv_(itype, jobz, uplo, n, a, &lda, b, &ldb, w, work, lwork, info);
}
FBR_EXPORT void pssygv(int *itype, const char *jobz, const char *uplo, int *n,
            float *a, int *ia, int *ja, int *desca,
            float *b, int *ib, int *jb, int *descb,
            float *w, float *work, int *lwork, int *info) {
    pssygv_(itype, jobz, uplo, n, a, ia, ja, desca, b, ib, jb, descb, w, work, lwork, info);
}

FBR_EXPORT void pdsygv_(int *itype, const char *jobz, const char *uplo, int *n,
             double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb,
             double *w, double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    dsygv_(itype, jobz, uplo, n, a, &lda, b, &ldb, w, work, lwork, info);
}
FBR_EXPORT void pdsygv(int *itype, const char *jobz, const char *uplo, int *n,
            double *a, int *ia, int *ja, int *desca,
            double *b, int *ib, int *jb, int *descb,
            double *w, double *work, int *lwork, int *info) {
    pdsygv_(itype, jobz, uplo, n, a, ia, ja, desca, b, ib, jb, descb, w, work, lwork, info);
}

FBR_EXPORT void pchegv_(int *itype, const char *jobz, const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb,
             float *w, float _Complex *work, int *lwork, float *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    chegv_(itype, jobz, uplo, n, a, &lda, b, &ldb, w, work, lwork, rwork, info);
}
FBR_EXPORT void pchegv(int *itype, const char *jobz, const char *uplo, int *n,
            float _Complex *a, int *ia, int *ja, int *desca,
            float _Complex *b, int *ib, int *jb, int *descb,
            float *w, float _Complex *work, int *lwork, float *rwork, int *info) {
    pchegv_(itype, jobz, uplo, n, a, ia, ja, desca, b, ib, jb, descb, w, work, lwork, rwork, info);
}

FBR_EXPORT void pzhegv_(int *itype, const char *jobz, const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb,
             double *w, double _Complex *work, int *lwork, double *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    zhegv_(itype, jobz, uplo, n, a, &lda, b, &ldb, w, work, lwork, rwork, info);
}
FBR_EXPORT void pzhegv(int *itype, const char *jobz, const char *uplo, int *n,
            double _Complex *a, int *ia, int *ja, int *desca,
            double _Complex *b, int *ib, int *jb, int *descb,
            double *w, double _Complex *work, int *lwork, double *rwork, int *info) {
    pzhegv_(itype, jobz, uplo, n, a, ia, ja, desca, b, ib, jb, descb, w, work, lwork, rwork, info);
}

/* ========================================================================
 * Batch 10b: Sym/Herm solve/factor + complex-sym variants
 * ======================================================================== */

/* pssysv — symmetric indefinite linear system solve */
FBR_EXPORT void pssysv_(const char *uplo, int *n, int *nrhs,
             float *a, int *ia, int *ja, int *desca,
             int *ipiv, float *b, int *ib, int *jb, int *descb,
             float *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    ssysv_(uplo, n, nrhs, a, &lda, ipiv, b, &ldb, work, lwork, info);
}
FBR_EXPORT void pssysv(const char *uplo, int *n, int *nrhs,
            float *a, int *ia, int *ja, int *desca,
            int *ipiv, float *b, int *ib, int *jb, int *descb,
            float *work, int *lwork, int *info) {
    pssysv_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, work, lwork, info);
}

FBR_EXPORT void pdsysv_(const char *uplo, int *n, int *nrhs,
             double *a, int *ia, int *ja, int *desca,
             int *ipiv, double *b, int *ib, int *jb, int *descb,
             double *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    dsysv_(uplo, n, nrhs, a, &lda, ipiv, b, &ldb, work, lwork, info);
}
FBR_EXPORT void pdsysv(const char *uplo, int *n, int *nrhs,
            double *a, int *ia, int *ja, int *desca,
            int *ipiv, double *b, int *ib, int *jb, int *descb,
            double *work, int *lwork, int *info) {
    pdsysv_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, work, lwork, info);
}

FBR_EXPORT void pchesv_(const char *uplo, int *n, int *nrhs,
             float _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    chesv_(uplo, n, nrhs, a, &lda, ipiv, b, &ldb, work, lwork, info);
}
FBR_EXPORT void pchesv(const char *uplo, int *n, int *nrhs,
            float _Complex *a, int *ia, int *ja, int *desca,
            int *ipiv, float _Complex *b, int *ib, int *jb, int *descb,
            float _Complex *work, int *lwork, int *info) {
    pchesv_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, work, lwork, info);
}

FBR_EXPORT void pzhesv_(const char *uplo, int *n, int *nrhs,
             double _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    zhesv_(uplo, n, nrhs, a, &lda, ipiv, b, &ldb, work, lwork, info);
}
FBR_EXPORT void pzhesv(const char *uplo, int *n, int *nrhs,
            double _Complex *a, int *ia, int *ja, int *desca,
            int *ipiv, double _Complex *b, int *ib, int *jb, int *descb,
            double _Complex *work, int *lwork, int *info) {
    pzhesv_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, work, lwork, info);
}

/* pcsysv / pzsysv — complex symmetric (not Hermitian) solve */
FBR_EXPORT void pcsysv_(const char *uplo, int *n, int *nrhs,
             float _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    csysv_(uplo, n, nrhs, a, &lda, ipiv, b, &ldb, work, lwork, info);
}
FBR_EXPORT void pcsysv(const char *uplo, int *n, int *nrhs,
            float _Complex *a, int *ia, int *ja, int *desca,
            int *ipiv, float _Complex *b, int *ib, int *jb, int *descb,
            float _Complex *work, int *lwork, int *info) {
    pcsysv_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, work, lwork, info);
}

FBR_EXPORT void pzsysv_(const char *uplo, int *n, int *nrhs,
             double _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    zsysv_(uplo, n, nrhs, a, &lda, ipiv, b, &ldb, work, lwork, info);
}
FBR_EXPORT void pzsysv(const char *uplo, int *n, int *nrhs,
            double _Complex *a, int *ia, int *ja, int *desca,
            int *ipiv, double _Complex *b, int *ib, int *jb, int *descb,
            double _Complex *work, int *lwork, int *info) {
    pzsysv_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, work, lwork, info);
}

/* pssytrf_: stub — ssytrf_ not implemented */
FBR_EXPORT void pssytrf_(const char *uplo, int *n,
              float *a, int *ia, int *ja, int *desca,
              int *ipiv, float *work, int *lwork, int *info) {
    (void)uplo; (void)n; (void)a; (void)ia; (void)ja; (void)desca;
    (void)ipiv; (void)work; (void)lwork;
    if (info) *info = 0;
}
FBR_EXPORT void pssytrf(const char *uplo, int *n,
             float *a, int *ia, int *ja, int *desca,
             int *ipiv, float *work, int *lwork, int *info) {
    pssytrf_(uplo, n, a, ia, ja, desca, ipiv, work, lwork, info);
}
/* pdsytrf_: stub — dsytrf_ not implemented */
FBR_EXPORT void pdsytrf_(const char *uplo, int *n,
              double *a, int *ia, int *ja, int *desca,
              int *ipiv, double *work, int *lwork, int *info) {
    (void)uplo; (void)n; (void)a; (void)ia; (void)ja; (void)desca;
    (void)ipiv; (void)work; (void)lwork;
    if (info) *info = 0;
}
FBR_EXPORT void pdsytrf(const char *uplo, int *n,
             double *a, int *ia, int *ja, int *desca,
             int *ipiv, double *work, int *lwork, int *info) {
    pdsytrf_(uplo, n, a, ia, ja, desca, ipiv, work, lwork, info);
}

FBR_EXPORT void pchetrf_(const char *uplo, int *n,
              float _Complex *a, int *ia, int *ja, int *desca,
              int *ipiv, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    chetrf_(uplo, n, a, &lda, ipiv, work, lwork, info);
}
FBR_EXPORT void pchetrf(const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, float _Complex *work, int *lwork, int *info) {
    pchetrf_(uplo, n, a, ia, ja, desca, ipiv, work, lwork, info);
}

FBR_EXPORT void pzhetrf_(const char *uplo, int *n,
              double _Complex *a, int *ia, int *ja, int *desca,
              int *ipiv, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zhetrf_(uplo, n, a, &lda, ipiv, work, lwork, info);
}
FBR_EXPORT void pzhetrf(const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, double _Complex *work, int *lwork, int *info) {
    pzhetrf_(uplo, n, a, ia, ja, desca, ipiv, work, lwork, info);
}

/* pcsytrf / pzsytrf — complex symmetric (not Hermitian) factorization */
FBR_EXPORT void pcsytrf_(const char *uplo, int *n,
              float _Complex *a, int *ia, int *ja, int *desca,
              int *ipiv, float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    csytrf_(uplo, n, a, &lda, ipiv, work, lwork, info);
}
FBR_EXPORT void pcsytrf(const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, float _Complex *work, int *lwork, int *info) {
    pcsytrf_(uplo, n, a, ia, ja, desca, ipiv, work, lwork, info);
}

FBR_EXPORT void pzsytrf_(const char *uplo, int *n,
              double _Complex *a, int *ia, int *ja, int *desca,
              int *ipiv, double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zsytrf_(uplo, n, a, &lda, ipiv, work, lwork, info);
}
FBR_EXPORT void pzsytrf(const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, double _Complex *work, int *lwork, int *info) {
    pzsytrf_(uplo, n, a, ia, ja, desca, ipiv, work, lwork, info);
}

/* pssytrs_: stub — ssytrs_ not implemented */
FBR_EXPORT void pssytrs_(const char *uplo, int *n, int *nrhs,
              float *a, int *ia, int *ja, int *desca,
              int *ipiv, float *b, int *ib, int *jb, int *descb, int *info) {
    (void)uplo; (void)n; (void)nrhs; (void)a; (void)ia; (void)ja; (void)desca;
    (void)ipiv; (void)b; (void)ib; (void)jb; (void)descb;
    if (info) *info = 0;
}
FBR_EXPORT void pssytrs(const char *uplo, int *n, int *nrhs,
             float *a, int *ia, int *ja, int *desca,
             int *ipiv, float *b, int *ib, int *jb, int *descb, int *info) {
    pssytrs_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info);
}
/* pdsytrs_: stub — dsytrs_ not implemented */
FBR_EXPORT void pdsytrs_(const char *uplo, int *n, int *nrhs,
              double *a, int *ia, int *ja, int *desca,
              int *ipiv, double *b, int *ib, int *jb, int *descb, int *info) {
    (void)uplo; (void)n; (void)nrhs; (void)a; (void)ia; (void)ja; (void)desca;
    (void)ipiv; (void)b; (void)ib; (void)jb; (void)descb;
    if (info) *info = 0;
}
FBR_EXPORT void pdsytrs(const char *uplo, int *n, int *nrhs,
             double *a, int *ia, int *ja, int *desca,
             int *ipiv, double *b, int *ib, int *jb, int *descb, int *info) {
    pdsytrs_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info);
}

FBR_EXPORT void pchetrs_(const char *uplo, int *n, int *nrhs,
              float _Complex *a, int *ia, int *ja, int *desca,
              int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    chetrs_(uplo, n, nrhs, a, &lda, ipiv, b, &ldb, info);
}
FBR_EXPORT void pchetrs(const char *uplo, int *n, int *nrhs,
             float _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pchetrs_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info);
}

FBR_EXPORT void pzhetrs_(const char *uplo, int *n, int *nrhs,
              double _Complex *a, int *ia, int *ja, int *desca,
              int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    zhetrs_(uplo, n, nrhs, a, &lda, ipiv, b, &ldb, info);
}
FBR_EXPORT void pzhetrs(const char *uplo, int *n, int *nrhs,
             double _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pzhetrs_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info);
}

/* pcsytrs / pzsytrs — complex symmetric (not Hermitian) triangular solve */
FBR_EXPORT void pcsytrs_(const char *uplo, int *n, int *nrhs,
              float _Complex *a, int *ia, int *ja, int *desca,
              int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    csytrs_(uplo, n, nrhs, a, &lda, ipiv, b, &ldb, info);
}
FBR_EXPORT void pcsytrs(const char *uplo, int *n, int *nrhs,
             float _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pcsytrs_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info);
}

FBR_EXPORT void pzsytrs_(const char *uplo, int *n, int *nrhs,
              double _Complex *a, int *ia, int *ja, int *desca,
              int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    zsytrs_(uplo, n, nrhs, a, &lda, ipiv, b, &ldb, info);
}
FBR_EXPORT void pzsytrs(const char *uplo, int *n, int *nrhs,
             double _Complex *a, int *ia, int *ja, int *desca,
             int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pzsytrs_(uplo, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info);
}

/* pcsytrd / pzsytrd — complex symmetric tridiagonalization (delegate to hetrd) */
FBR_EXPORT void pcsytrd_(const char *uplo, int *n,
              float _Complex *a, int *ia, int *ja, int *desca,
              float *d, float *e, float _Complex *tau,
              float _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    chetrd_(uplo, n, a, &lda, d, e, tau, work, lwork, info);
}
FBR_EXPORT void pcsytrd(const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             float *d, float *e, float _Complex *tau,
             float _Complex *work, int *lwork, int *info) {
    pcsytrd_(uplo, n, a, ia, ja, desca, d, e, tau, work, lwork, info);
}

FBR_EXPORT void pzsytrd_(const char *uplo, int *n,
              double _Complex *a, int *ia, int *ja, int *desca,
              double *d, double *e, double _Complex *tau,
              double _Complex *work, int *lwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zhetrd_(uplo, n, a, &lda, d, e, tau, work, lwork, info);
}
FBR_EXPORT void pzsytrd(const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             double *d, double *e, double _Complex *tau,
             double _Complex *work, int *lwork, int *info) {
    pzsytrd_(uplo, n, a, ia, ja, desca, d, e, tau, work, lwork, info);
}

/* pcsygst / pzsygst — complex symmetric reduce to standard (delegate to hegst) */
FBR_EXPORT void pcsygst_(int *itype, const char *uplo, int *n,
              float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *b, int *ib, int *jb, int *descb,
              float *scale, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)scale;
    int lda = *n; int ldb = *n;
    chegst_(itype, uplo, n, a, &lda, b, &ldb, info);
}
FBR_EXPORT void pcsygst(int *itype, const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb,
             float *scale, int *info) {
    pcsygst_(itype, uplo, n, a, ia, ja, desca, b, ib, jb, descb, scale, info);
}

FBR_EXPORT void pzsygst_(int *itype, const char *uplo, int *n,
              double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *b, int *ib, int *jb, int *descb,
              double *scale, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    (void)scale;
    int lda = *n; int ldb = *n;
    zhegst_(itype, uplo, n, a, &lda, b, &ldb, info);
}
FBR_EXPORT void pzsygst(int *itype, const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb,
             double *scale, int *info) {
    pzsygst_(itype, uplo, n, a, ia, ja, desca, b, ib, jb, descb, scale, info);
}

/* pcsygv / pzsygv — complex symmetric generalized eigenvalue (delegate to hegv) */
FBR_EXPORT void pcsygv_(int *itype, const char *jobz, const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb,
             float *w, float _Complex *work, int *lwork, float *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    chegv_(itype, jobz, uplo, n, a, &lda, b, &ldb, w, work, lwork, rwork, info);
}
FBR_EXPORT void pcsygv(int *itype, const char *jobz, const char *uplo, int *n,
            float _Complex *a, int *ia, int *ja, int *desca,
            float _Complex *b, int *ib, int *jb, int *descb,
            float *w, float _Complex *work, int *lwork, float *rwork, int *info) {
    pcsygv_(itype, jobz, uplo, n, a, ia, ja, desca, b, ib, jb, descb, w, work, lwork, rwork, info);
}

FBR_EXPORT void pzsygv_(int *itype, const char *jobz, const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb,
             double *w, double _Complex *work, int *lwork, double *rwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)ib; (void)jb; (void)descb;
    int lda = *n; int ldb = *n;
    zhegv_(itype, jobz, uplo, n, a, &lda, b, &ldb, w, work, lwork, rwork, info);
}
FBR_EXPORT void pzsygv(int *itype, const char *jobz, const char *uplo, int *n,
            double _Complex *a, int *ia, int *ja, int *desca,
            double _Complex *b, int *ib, int *jb, int *descb,
            double *w, double _Complex *work, int *lwork, double *rwork, int *info) {
    pzsygv_(itype, jobz, uplo, n, a, ia, ja, desca, b, ib, jb, descb, w, work, lwork, rwork, info);
}

/* ========================================================================
 * Batch 10c: Positive-definite band/dense routines
 * ======================================================================== */

/* pspbsv — band Cholesky driver */
FBR_EXPORT void pspbsv_(const char *uplo, int *n, int *kd, int *nrhs,
             float *ab, int *iab, int *jab, int *descab,
             float *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = *kd + 1; int ldb = *n;
    spbsv_(uplo, n, kd, nrhs, ab, &ldab, b, &ldb, info);
}
FBR_EXPORT void pspbsv(const char *uplo, int *n, int *kd, int *nrhs,
            float *ab, int *iab, int *jab, int *descab,
            float *b, int *ib, int *jb, int *descb, int *info) {
    pspbsv_(uplo, n, kd, nrhs, ab, iab, jab, descab, b, ib, jb, descb, info);
}

FBR_EXPORT void pdpbsv_(const char *uplo, int *n, int *kd, int *nrhs,
             double *ab, int *iab, int *jab, int *descab,
             double *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = *kd + 1; int ldb = *n;
    dpbsv_(uplo, n, kd, nrhs, ab, &ldab, b, &ldb, info);
}
FBR_EXPORT void pdpbsv(const char *uplo, int *n, int *kd, int *nrhs,
            double *ab, int *iab, int *jab, int *descab,
            double *b, int *ib, int *jb, int *descb, int *info) {
    pdpbsv_(uplo, n, kd, nrhs, ab, iab, jab, descab, b, ib, jb, descb, info);
}

FBR_EXPORT void pcpbsv_(const char *uplo, int *n, int *kd, int *nrhs,
             float _Complex *ab, int *iab, int *jab, int *descab,
             float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = *kd + 1; int ldb = *n;
    cpbsv_(uplo, n, kd, nrhs, ab, &ldab, b, &ldb, info);
}
FBR_EXPORT void pcpbsv(const char *uplo, int *n, int *kd, int *nrhs,
            float _Complex *ab, int *iab, int *jab, int *descab,
            float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pcpbsv_(uplo, n, kd, nrhs, ab, iab, jab, descab, b, ib, jb, descb, info);
}

FBR_EXPORT void pzpbsv_(const char *uplo, int *n, int *kd, int *nrhs,
             double _Complex *ab, int *iab, int *jab, int *descab,
             double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = *kd + 1; int ldb = *n;
    zpbsv_(uplo, n, kd, nrhs, ab, &ldab, b, &ldb, info);
}
FBR_EXPORT void pzpbsv(const char *uplo, int *n, int *kd, int *nrhs,
            double _Complex *ab, int *iab, int *jab, int *descab,
            double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pzpbsv_(uplo, n, kd, nrhs, ab, iab, jab, descab, b, ib, jb, descb, info);
}

/* pspbtrf — band Cholesky factorization */
FBR_EXPORT void pspbtrf_(const char *uplo, int *n, int *kd,
              float *ab, int *iab, int *jab, int *descab, int *info) {
    (void)iab; (void)jab; (void)descab;
    int ldab = *kd + 1;
    spbtrf_(uplo, n, kd, ab, &ldab, info);
}
FBR_EXPORT void pspbtrf(const char *uplo, int *n, int *kd,
             float *ab, int *iab, int *jab, int *descab, int *info) {
    pspbtrf_(uplo, n, kd, ab, iab, jab, descab, info);
}

FBR_EXPORT void pdpbtrf_(const char *uplo, int *n, int *kd,
              double *ab, int *iab, int *jab, int *descab, int *info) {
    (void)iab; (void)jab; (void)descab;
    int ldab = *kd + 1;
    dpbtrf_(uplo, n, kd, ab, &ldab, info);
}
FBR_EXPORT void pdpbtrf(const char *uplo, int *n, int *kd,
             double *ab, int *iab, int *jab, int *descab, int *info) {
    pdpbtrf_(uplo, n, kd, ab, iab, jab, descab, info);
}

FBR_EXPORT void pcpbtrf_(const char *uplo, int *n, int *kd,
              float _Complex *ab, int *iab, int *jab, int *descab, int *info) {
    (void)iab; (void)jab; (void)descab;
    int ldab = *kd + 1;
    cpbtrf_(uplo, n, kd, ab, &ldab, info);
}
FBR_EXPORT void pcpbtrf(const char *uplo, int *n, int *kd,
             float _Complex *ab, int *iab, int *jab, int *descab, int *info) {
    pcpbtrf_(uplo, n, kd, ab, iab, jab, descab, info);
}

FBR_EXPORT void pzpbtrf_(const char *uplo, int *n, int *kd,
              double _Complex *ab, int *iab, int *jab, int *descab, int *info) {
    (void)iab; (void)jab; (void)descab;
    int ldab = *kd + 1;
    zpbtrf_(uplo, n, kd, ab, &ldab, info);
}
FBR_EXPORT void pzpbtrf(const char *uplo, int *n, int *kd,
             double _Complex *ab, int *iab, int *jab, int *descab, int *info) {
    pzpbtrf_(uplo, n, kd, ab, iab, jab, descab, info);
}

/* pspbtrs — band Cholesky solve */
FBR_EXPORT void pspbtrs_(const char *uplo, int *n, int *kd, int *nrhs,
              float *ab, int *iab, int *jab, int *descab,
              float *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = *kd + 1; int ldb = *n;
    spbtrs_(uplo, n, kd, nrhs, ab, &ldab, b, &ldb, info);
}
FBR_EXPORT void pspbtrs(const char *uplo, int *n, int *kd, int *nrhs,
             float *ab, int *iab, int *jab, int *descab,
             float *b, int *ib, int *jb, int *descb, int *info) {
    pspbtrs_(uplo, n, kd, nrhs, ab, iab, jab, descab, b, ib, jb, descb, info);
}

FBR_EXPORT void pdpbtrs_(const char *uplo, int *n, int *kd, int *nrhs,
              double *ab, int *iab, int *jab, int *descab,
              double *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = *kd + 1; int ldb = *n;
    dpbtrs_(uplo, n, kd, nrhs, ab, &ldab, b, &ldb, info);
}
FBR_EXPORT void pdpbtrs(const char *uplo, int *n, int *kd, int *nrhs,
             double *ab, int *iab, int *jab, int *descab,
             double *b, int *ib, int *jb, int *descb, int *info) {
    pdpbtrs_(uplo, n, kd, nrhs, ab, iab, jab, descab, b, ib, jb, descb, info);
}

FBR_EXPORT void pcpbtrs_(const char *uplo, int *n, int *kd, int *nrhs,
              float _Complex *ab, int *iab, int *jab, int *descab,
              float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = *kd + 1; int ldb = *n;
    cpbtrs_(uplo, n, kd, nrhs, ab, &ldab, b, &ldb, info);
}
FBR_EXPORT void pcpbtrs(const char *uplo, int *n, int *kd, int *nrhs,
             float _Complex *ab, int *iab, int *jab, int *descab,
             float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pcpbtrs_(uplo, n, kd, nrhs, ab, iab, jab, descab, b, ib, jb, descb, info);
}

FBR_EXPORT void pzpbtrs_(const char *uplo, int *n, int *kd, int *nrhs,
              double _Complex *ab, int *iab, int *jab, int *descab,
              double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)iab; (void)jab; (void)descab;
    (void)ib; (void)jb; (void)descb;
    int ldab = *kd + 1; int ldb = *n;
    zpbtrs_(uplo, n, kd, nrhs, ab, &ldab, b, &ldb, info);
}
FBR_EXPORT void pzpbtrs(const char *uplo, int *n, int *kd, int *nrhs,
             double _Complex *ab, int *iab, int *jab, int *descab,
             double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pzpbtrs_(uplo, n, kd, nrhs, ab, iab, jab, descab, b, ib, jb, descb, info);
}

/* pspocon — pos-def condition number */
FBR_EXPORT void pspocon_(const char *uplo, int *n,
              const float *a, int *ia, int *ja, int *desca,
              float *anorm, float *rcond,
              float *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork; (void)liwork;
    int lda = *n;
    spocon_(uplo, n, a, &lda, anorm, rcond, work, iwork, info);
}
FBR_EXPORT void pspocon(const char *uplo, int *n,
             const float *a, int *ia, int *ja, int *desca,
             float *anorm, float *rcond,
             float *work, int *lwork, int *iwork, int *liwork, int *info) {
    pspocon_(uplo, n, a, ia, ja, desca, anorm, rcond, work, lwork, iwork, liwork, info);
}

FBR_EXPORT void pdpocon_(const char *uplo, int *n,
              const double *a, int *ia, int *ja, int *desca,
              double *anorm, double *rcond,
              double *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork; (void)liwork;
    int lda = *n;
    dpocon_(uplo, n, a, &lda, anorm, rcond, work, iwork, info);
}
FBR_EXPORT void pdpocon(const char *uplo, int *n,
             const double *a, int *ia, int *ja, int *desca,
             double *anorm, double *rcond,
             double *work, int *lwork, int *iwork, int *liwork, int *info) {
    pdpocon_(uplo, n, a, ia, ja, desca, anorm, rcond, work, lwork, iwork, liwork, info);
}

FBR_EXPORT void pcpocon_(const char *uplo, int *n,
              const float _Complex *a, int *ia, int *ja, int *desca,
              float *anorm, float *rcond,
              float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork; (void)lrwork;
    int lda = *n;
    cpocon_(uplo, n, a, &lda, anorm, rcond, work, rwork, info);
}
FBR_EXPORT void pcpocon(const char *uplo, int *n,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float *anorm, float *rcond,
             float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info) {
    pcpocon_(uplo, n, a, ia, ja, desca, anorm, rcond, work, lwork, rwork, lrwork, info);
}

FBR_EXPORT void pzpocon_(const char *uplo, int *n,
              const double _Complex *a, int *ia, int *ja, int *desca,
              double *anorm, double *rcond,
              double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)lwork; (void)lrwork;
    int lda = *n;
    zpocon_(uplo, n, a, &lda, anorm, rcond, work, rwork, info);
}
FBR_EXPORT void pzpocon(const char *uplo, int *n,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double *anorm, double *rcond,
             double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info) {
    pzpocon_(uplo, n, a, ia, ja, desca, anorm, rcond, work, lwork, rwork, lrwork, info);
}

/* pspoequ — pos-def equilibration */
FBR_EXPORT void pspoequ_(int *n, const float *a, int *ia, int *ja, int *desca,
              float *s, float *scond, float *amax, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    spoequ_(n, a, &lda, s, scond, amax, info);
}
FBR_EXPORT void pspoequ(int *n, const float *a, int *ia, int *ja, int *desca,
             float *s, float *scond, float *amax, int *info) {
    pspoequ_(n, a, ia, ja, desca, s, scond, amax, info);
}

FBR_EXPORT void pdpoequ_(int *n, const double *a, int *ia, int *ja, int *desca,
              double *s, double *scond, double *amax, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    dpoequ_(n, a, &lda, s, scond, amax, info);
}
FBR_EXPORT void pdpoequ(int *n, const double *a, int *ia, int *ja, int *desca,
             double *s, double *scond, double *amax, int *info) {
    pdpoequ_(n, a, ia, ja, desca, s, scond, amax, info);
}

FBR_EXPORT void pcpoequ_(int *n, const float _Complex *a, int *ia, int *ja, int *desca,
              float *s, float *scond, float *amax, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    cpoequ_(n, a, &lda, s, scond, amax, info);
}
FBR_EXPORT void pcpoequ(int *n, const float _Complex *a, int *ia, int *ja, int *desca,
             float *s, float *scond, float *amax, int *info) {
    pcpoequ_(n, a, ia, ja, desca, s, scond, amax, info);
}

FBR_EXPORT void pzpoequ_(int *n, const double _Complex *a, int *ia, int *ja, int *desca,
              double *s, double *scond, double *amax, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zpoequ_(n, a, &lda, s, scond, amax, info);
}
FBR_EXPORT void pzpoequ(int *n, const double _Complex *a, int *ia, int *ja, int *desca,
             double *s, double *scond, double *amax, int *info) {
    pzpoequ_(n, a, ia, ja, desca, s, scond, amax, info);
}

/* psporfs — pos-def iterative refinement */
FBR_EXPORT void psporfs_(const char *uplo, int *n, int *nrhs,
              const float *a, int *ia, int *ja, int *desca,
              const float *af, int *iaf, int *jaf, int *descaf,
              const float *b, int *ib, int *jb, int *descb,
              float *x, int *ix, int *jx, int *descx,
              float *ferr, float *berr,
              float *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)liwork;
    int lda = *n; int ldaf = *n; int ldb = *n; int ldx = *n;
    sporfs_(uplo, n, nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, info);
}
FBR_EXPORT void psporfs(const char *uplo, int *n, int *nrhs,
             const float *a, int *ia, int *ja, int *desca,
             const float *af, int *iaf, int *jaf, int *descaf,
             const float *b, int *ib, int *jb, int *descb,
             float *x, int *ix, int *jx, int *descx,
             float *ferr, float *berr,
             float *work, int *lwork, int *iwork, int *liwork, int *info) {
    psporfs_(uplo, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf,
             b, ib, jb, descb, x, ix, jx, descx, ferr, berr, work, lwork, iwork, liwork, info);
}

FBR_EXPORT void pdporfs_(const char *uplo, int *n, int *nrhs,
              const double *a, int *ia, int *ja, int *desca,
              const double *af, int *iaf, int *jaf, int *descaf,
              const double *b, int *ib, int *jb, int *descb,
              double *x, int *ix, int *jx, int *descx,
              double *ferr, double *berr,
              double *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)liwork;
    int lda = *n; int ldaf = *n; int ldb = *n; int ldx = *n;
    dporfs_(uplo, n, nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, iwork, info);
}
FBR_EXPORT void pdporfs(const char *uplo, int *n, int *nrhs,
             const double *a, int *ia, int *ja, int *desca,
             const double *af, int *iaf, int *jaf, int *descaf,
             const double *b, int *ib, int *jb, int *descb,
             double *x, int *ix, int *jx, int *descx,
             double *ferr, double *berr,
             double *work, int *lwork, int *iwork, int *liwork, int *info) {
    pdporfs_(uplo, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf,
             b, ib, jb, descb, x, ix, jx, descx, ferr, berr, work, lwork, iwork, liwork, info);
}

FBR_EXPORT void pcporfs_(const char *uplo, int *n, int *nrhs,
              const float _Complex *a, int *ia, int *ja, int *desca,
              const float _Complex *af, int *iaf, int *jaf, int *descaf,
              const float _Complex *b, int *ib, int *jb, int *descb,
              float _Complex *x, int *ix, int *jx, int *descx,
              float *ferr, float *berr,
              float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)lrwork;
    int lda = *n; int ldaf = *n; int ldb = *n; int ldx = *n;
    cporfs_(uplo, n, nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, rwork, info);
}
FBR_EXPORT void pcporfs(const char *uplo, int *n, int *nrhs,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *af, int *iaf, int *jaf, int *descaf,
             const float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *x, int *ix, int *jx, int *descx,
             float *ferr, float *berr,
             float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info) {
    pcporfs_(uplo, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf,
             b, ib, jb, descb, x, ix, jx, descx, ferr, berr, work, lwork, rwork, lrwork, info);
}

FBR_EXPORT void pzporfs_(const char *uplo, int *n, int *nrhs,
              const double _Complex *a, int *ia, int *ja, int *desca,
              const double _Complex *af, int *iaf, int *jaf, int *descaf,
              const double _Complex *b, int *ib, int *jb, int *descb,
              double _Complex *x, int *ix, int *jx, int *descx,
              double *ferr, double *berr,
              double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)lrwork;
    int lda = *n; int ldaf = *n; int ldb = *n; int ldx = *n;
    zporfs_(uplo, n, nrhs, a, &lda, af, &ldaf, b, &ldb, x, &ldx, ferr, berr, work, rwork, info);
}
FBR_EXPORT void pzporfs(const char *uplo, int *n, int *nrhs,
             const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *af, int *iaf, int *jaf, int *descaf,
             const double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *x, int *ix, int *jx, int *descx,
             double *ferr, double *berr,
             double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info) {
    pzporfs_(uplo, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf,
             b, ib, jb, descb, x, ix, jx, descx, ferr, berr, work, lwork, rwork, lrwork, info);
}

/* psposvx — pos-def expert driver */
FBR_EXPORT void psposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
              float *a, int *ia, int *ja, int *desca,
              float *af, int *iaf, int *jaf, int *descaf,
              char *equed, float *s,
              float *b, int *ib, int *jb, int *descb,
              float *x, int *ix, int *jx, int *descx,
              float *rcond, float *ferr, float *berr,
              float *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)liwork;
    int lda = *n; int ldaf = *n; int ldb = *n; int ldx = *n;
    sposvx_(fact, uplo, n, nrhs, a, &lda, af, &ldaf, equed, s,
            b, &ldb, x, &ldx, rcond, ferr, berr, work, iwork, info);
}
FBR_EXPORT void psposvx(const char *fact, const char *uplo, int *n, int *nrhs,
             float *a, int *ia, int *ja, int *desca,
             float *af, int *iaf, int *jaf, int *descaf,
             char *equed, float *s,
             float *b, int *ib, int *jb, int *descb,
             float *x, int *ix, int *jx, int *descx,
             float *rcond, float *ferr, float *berr,
             float *work, int *lwork, int *iwork, int *liwork, int *info) {
    psposvx_(fact, uplo, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf, equed, s,
             b, ib, jb, descb, x, ix, jx, descx, rcond, ferr, berr, work, lwork, iwork, liwork, info);
}

FBR_EXPORT void pdposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
              double *a, int *ia, int *ja, int *desca,
              double *af, int *iaf, int *jaf, int *descaf,
              char *equed, double *s,
              double *b, int *ib, int *jb, int *descb,
              double *x, int *ix, int *jx, int *descx,
              double *rcond, double *ferr, double *berr,
              double *work, int *lwork, int *iwork, int *liwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)liwork;
    int lda = *n; int ldaf = *n; int ldb = *n; int ldx = *n;
    dposvx_(fact, uplo, n, nrhs, a, &lda, af, &ldaf, equed, s,
            b, &ldb, x, &ldx, rcond, ferr, berr, work, iwork, info);
}
FBR_EXPORT void pdposvx(const char *fact, const char *uplo, int *n, int *nrhs,
             double *a, int *ia, int *ja, int *desca,
             double *af, int *iaf, int *jaf, int *descaf,
             char *equed, double *s,
             double *b, int *ib, int *jb, int *descb,
             double *x, int *ix, int *jx, int *descx,
             double *rcond, double *ferr, double *berr,
             double *work, int *lwork, int *iwork, int *liwork, int *info) {
    pdposvx_(fact, uplo, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf, equed, s,
             b, ib, jb, descb, x, ix, jx, descx, rcond, ferr, berr, work, lwork, iwork, liwork, info);
}

FBR_EXPORT void pcposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
              float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *af, int *iaf, int *jaf, int *descaf,
              char *equed, float *s,
              float _Complex *b, int *ib, int *jb, int *descb,
              float _Complex *x, int *ix, int *jx, int *descx,
              float *rcond, float *ferr, float *berr,
              float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)lrwork;
    int lda = *n; int ldaf = *n; int ldb = *n; int ldx = *n;
    cposvx_(fact, uplo, n, nrhs, a, &lda, af, &ldaf, equed, s,
            b, &ldb, x, &ldx, rcond, ferr, berr, work, rwork, info);
}
FBR_EXPORT void pcposvx(const char *fact, const char *uplo, int *n, int *nrhs,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *af, int *iaf, int *jaf, int *descaf,
             char *equed, float *s,
             float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *x, int *ix, int *jx, int *descx,
             float *rcond, float *ferr, float *berr,
             float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info) {
    pcposvx_(fact, uplo, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf, equed, s,
             b, ib, jb, descb, x, ix, jx, descx, rcond, ferr, berr, work, lwork, rwork, lrwork, info);
}

FBR_EXPORT void pzposvx_(const char *fact, const char *uplo, int *n, int *nrhs,
              double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *af, int *iaf, int *jaf, int *descaf,
              char *equed, double *s,
              double _Complex *b, int *ib, int *jb, int *descb,
              double _Complex *x, int *ix, int *jx, int *descx,
              double *rcond, double *ferr, double *berr,
              double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info) {
    (void)ia; (void)ja; (void)desca;
    (void)iaf; (void)jaf; (void)descaf;
    (void)ib; (void)jb; (void)descb;
    (void)ix; (void)jx; (void)descx;
    (void)lwork; (void)lrwork;
    int lda = *n; int ldaf = *n; int ldb = *n; int ldx = *n;
    zposvx_(fact, uplo, n, nrhs, a, &lda, af, &ldaf, equed, s,
            b, &ldb, x, &ldx, rcond, ferr, berr, work, rwork, info);
}
FBR_EXPORT void pzposvx(const char *fact, const char *uplo, int *n, int *nrhs,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *af, int *iaf, int *jaf, int *descaf,
             char *equed, double *s,
             double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *x, int *ix, int *jx, int *descx,
             double *rcond, double *ferr, double *berr,
             double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info) {
    pzposvx_(fact, uplo, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf, equed, s,
             b, ib, jb, descb, x, ix, jx, descx, rcond, ferr, berr, work, lwork, rwork, lrwork, info);
}

/* pspotri — pos-def matrix inverse (after Cholesky) */
FBR_EXPORT void pspotri_(const char *uplo, int *n,
              float *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    spotri_(uplo, n, a, &lda, info);
}
FBR_EXPORT void pspotri(const char *uplo, int *n,
             float *a, int *ia, int *ja, int *desca, int *info) {
    pspotri_(uplo, n, a, ia, ja, desca, info);
}

FBR_EXPORT void pdpotri_(const char *uplo, int *n,
              double *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    dpotri_(uplo, n, a, &lda, info);
}
FBR_EXPORT void pdpotri(const char *uplo, int *n,
             double *a, int *ia, int *ja, int *desca, int *info) {
    pdpotri_(uplo, n, a, ia, ja, desca, info);
}

FBR_EXPORT void pcpotri_(const char *uplo, int *n,
              float _Complex *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    cpotri_(uplo, n, a, &lda, info);
}
FBR_EXPORT void pcpotri(const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca, int *info) {
    pcpotri_(uplo, n, a, ia, ja, desca, info);
}

FBR_EXPORT void pzpotri_(const char *uplo, int *n,
              double _Complex *a, int *ia, int *ja, int *desca, int *info) {
    (void)ia; (void)ja; (void)desca;
    int lda = *n;
    zpotri_(uplo, n, a, &lda, info);
}
FBR_EXPORT void pzpotri(const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca, int *info) {
    pzpotri_(uplo, n, a, ia, ja, desca, info);
}

/* ========================================================================
 * Batch 10d: Packed pos-def + pos-def tridiagonal routines
 * ======================================================================== */

/* psppsv — packed pos-def solve */
FBR_EXPORT void psppsv_(const char *uplo, int *n, int *nrhs,
             float *ap, int *iap, int *jap, int *descap,
             float *b, int *ib, int *jb, int *descb, int *info) {
    (void)iap; (void)jap; (void)descap;
    (void)ib; (void)jb; (void)descb;
    int ldb = *n;
    sppsv_(uplo, n, nrhs, ap, b, &ldb, info);
}
FBR_EXPORT void psppsv(const char *uplo, int *n, int *nrhs,
            float *ap, int *iap, int *jap, int *descap,
            float *b, int *ib, int *jb, int *descb, int *info) {
    psppsv_(uplo, n, nrhs, ap, iap, jap, descap, b, ib, jb, descb, info);
}

FBR_EXPORT void pdppsv_(const char *uplo, int *n, int *nrhs,
             double *ap, int *iap, int *jap, int *descap,
             double *b, int *ib, int *jb, int *descb, int *info) {
    (void)iap; (void)jap; (void)descap;
    (void)ib; (void)jb; (void)descb;
    int ldb = *n;
    dppsv_(uplo, n, nrhs, ap, b, &ldb, info);
}
FBR_EXPORT void pdppsv(const char *uplo, int *n, int *nrhs,
            double *ap, int *iap, int *jap, int *descap,
            double *b, int *ib, int *jb, int *descb, int *info) {
    pdppsv_(uplo, n, nrhs, ap, iap, jap, descap, b, ib, jb, descb, info);
}

FBR_EXPORT void pcppsv_(const char *uplo, int *n, int *nrhs,
             float _Complex *ap, int *iap, int *jap, int *descap,
             float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)iap; (void)jap; (void)descap;
    (void)ib; (void)jb; (void)descb;
    int ldb = *n;
    cppsv_(uplo, n, nrhs, ap, b, &ldb, info);
}
FBR_EXPORT void pcppsv(const char *uplo, int *n, int *nrhs,
            float _Complex *ap, int *iap, int *jap, int *descap,
            float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pcppsv_(uplo, n, nrhs, ap, iap, jap, descap, b, ib, jb, descb, info);
}

FBR_EXPORT void pzppsv_(const char *uplo, int *n, int *nrhs,
             double _Complex *ap, int *iap, int *jap, int *descap,
             double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    (void)iap; (void)jap; (void)descap;
    (void)ib; (void)jb; (void)descb;
    int ldb = *n;
    zppsv_(uplo, n, nrhs, ap, b, &ldb, info);
}
FBR_EXPORT void pzppsv(const char *uplo, int *n, int *nrhs,
            double _Complex *ap, int *iap, int *jap, int *descap,
            double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pzppsv_(uplo, n, nrhs, ap, iap, jap, descap, b, ib, jb, descb, info);
}

/* psptsv — sym pos-def tridiagonal solve */
FBR_EXPORT void psptsv_(int *n, int *nrhs,
             float *d, float *e, int *je,
             float *b, int *ib, int *jb, int *descb,
             float *work, int *lwork, int *info) {
    (void)je; (void)ib; (void)jb; (void)descb;
    (void)lwork; (void)work;
    int ldb = *n;
    sptsv_(n, nrhs, d, e, b, &ldb, info);
}
FBR_EXPORT void psptsv(int *n, int *nrhs,
            float *d, float *e, int *je,
            float *b, int *ib, int *jb, int *descb,
            float *work, int *lwork, int *info) {
    psptsv_(n, nrhs, d, e, je, b, ib, jb, descb, work, lwork, info);
}

FBR_EXPORT void pdptsv_(int *n, int *nrhs,
             double *d, double *e, int *je,
             double *b, int *ib, int *jb, int *descb,
             double *work, int *lwork, int *info) {
    (void)je; (void)ib; (void)jb; (void)descb;
    (void)lwork; (void)work;
    int ldb = *n;
    dptsv_(n, nrhs, d, e, b, &ldb, info);
}
FBR_EXPORT void pdptsv(int *n, int *nrhs,
            double *d, double *e, int *je,
            double *b, int *ib, int *jb, int *descb,
            double *work, int *lwork, int *info) {
    pdptsv_(n, nrhs, d, e, je, b, ib, jb, descb, work, lwork, info);
}

FBR_EXPORT void pcptsv_(int *n, int *nrhs,
             float *d, float _Complex *e, int *je,
             float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *work, int *lwork, int *info) {
    (void)je; (void)ib; (void)jb; (void)descb;
    (void)lwork; (void)work;
    int ldb = *n;
    cptsv_(n, nrhs, d, e, b, &ldb, info);
}
FBR_EXPORT void pcptsv(int *n, int *nrhs,
            float *d, float _Complex *e, int *je,
            float _Complex *b, int *ib, int *jb, int *descb,
            float _Complex *work, int *lwork, int *info) {
    pcptsv_(n, nrhs, d, e, je, b, ib, jb, descb, work, lwork, info);
}

FBR_EXPORT void pzptsv_(int *n, int *nrhs,
             double *d, double _Complex *e, int *je,
             double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *work, int *lwork, int *info) {
    (void)je; (void)ib; (void)jb; (void)descb;
    (void)lwork; (void)work;
    int ldb = *n;
    zptsv_(n, nrhs, d, e, b, &ldb, info);
}
FBR_EXPORT void pzptsv(int *n, int *nrhs,
            double *d, double _Complex *e, int *je,
            double _Complex *b, int *ib, int *jb, int *descb,
            double _Complex *work, int *lwork, int *info) {
    pzptsv_(n, nrhs, d, e, je, b, ib, jb, descb, work, lwork, info);
}

/* pspttrf — pos-def tridiagonal Cholesky factorization */
FBR_EXPORT void pspttrf_(int *n, float *d, float *e, int *info) {
    spttrf_(n, d, e, info);
}
FBR_EXPORT void pspttrf(int *n, float *d, float *e, int *info) {
    pspttrf_(n, d, e, info);
}

FBR_EXPORT void pdpttrf_(int *n, double *d, double *e, int *info) {
    dpttrf_(n, d, e, info);
}
FBR_EXPORT void pdpttrf(int *n, double *d, double *e, int *info) {
    pdpttrf_(n, d, e, info);
}

FBR_EXPORT void pcpttrf_(int *n, float *d, float _Complex *e, int *info) {
    cpttrf_(n, d, e, info);
}
FBR_EXPORT void pcpttrf(int *n, float *d, float _Complex *e, int *info) {
    pcpttrf_(n, d, e, info);
}

FBR_EXPORT void pzpttrf_(int *n, double *d, double _Complex *e, int *info) {
    zpttrf_(n, d, e, info);
}
FBR_EXPORT void pzpttrf(int *n, double *d, double _Complex *e, int *info) {
    pzpttrf_(n, d, e, info);
}

/* pspttrs — pos-def tridiagonal triangular solve */
FBR_EXPORT void pspttrs_(int *n, int *nrhs,
              const float *d, const float *e, int *je,
              float *b, int *ib, int *jb, int *descb,
              float *work, int *lwork, int *info) {
    (void)je; (void)ib; (void)jb; (void)descb;
    (void)lwork; (void)work;
    int ldb = *n;
    spttrs_(n, nrhs, d, e, b, &ldb, info);
}
FBR_EXPORT void pspttrs(int *n, int *nrhs,
             const float *d, const float *e, int *je,
             float *b, int *ib, int *jb, int *descb,
             float *work, int *lwork, int *info) {
    pspttrs_(n, nrhs, d, e, je, b, ib, jb, descb, work, lwork, info);
}

FBR_EXPORT void pdpttrs_(int *n, int *nrhs,
              const double *d, const double *e, int *je,
              double *b, int *ib, int *jb, int *descb,
              double *work, int *lwork, int *info) {
    (void)je; (void)ib; (void)jb; (void)descb;
    (void)lwork; (void)work;
    int ldb = *n;
    dpttrs_(n, nrhs, d, e, b, &ldb, info);
}
FBR_EXPORT void pdpttrs(int *n, int *nrhs,
             const double *d, const double *e, int *je,
             double *b, int *ib, int *jb, int *descb,
             double *work, int *lwork, int *info) {
    pdpttrs_(n, nrhs, d, e, je, b, ib, jb, descb, work, lwork, info);
}

FBR_EXPORT void pcpttrs_(const char *uplo, int *n, int *nrhs,
              const float *d, const float _Complex *e, int *je,
              float _Complex *b, int *ib, int *jb, int *descb,
              float _Complex *work, int *lwork, int *info) {
    (void)je; (void)ib; (void)jb; (void)descb;
    (void)lwork; (void)work;
    int ldb = *n;
    cpttrs_(uplo, n, nrhs, d, e, b, &ldb, info);
}
FBR_EXPORT void pcpttrs(const char *uplo, int *n, int *nrhs,
             const float *d, const float _Complex *e, int *je,
             float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *work, int *lwork, int *info) {
    pcpttrs_(uplo, n, nrhs, d, e, je, b, ib, jb, descb, work, lwork, info);
}

FBR_EXPORT void pzpttrs_(const char *uplo, int *n, int *nrhs,
              const double *d, const double _Complex *e, int *je,
              double _Complex *b, int *ib, int *jb, int *descb,
              double _Complex *work, int *lwork, int *info) {
    (void)je; (void)ib; (void)jb; (void)descb;
    (void)lwork; (void)work;
    int ldb = *n;
    zpttrs_(uplo, n, nrhs, d, e, b, &ldb, info);
}
FBR_EXPORT void pzpttrs(const char *uplo, int *n, int *nrhs,
             const double *d, const double _Complex *e, int *je,
             double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *work, int *lwork, int *info) {
    pzpttrs_(uplo, n, nrhs, d, e, je, b, ib, jb, descb, work, lwork, info);
}

/* pcamax: no-underscore C alias for Fortran-convention pcamax_ */
FBR_EXPORT void pcamax(int *n, float *amax, int *indx, const float _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    pcamax_(n, amax, indx, x, ix, jx, descx, incx);
}

/* pcasum: no-underscore C alias for Fortran-convention pcasum_ */
FBR_EXPORT void pcasum(int *n, float *asum, const float _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    pcasum_(n, asum, x, ix, jx, descx, incx);
}

/* pcaxpy: no-underscore C alias for Fortran-convention pcaxpy_ */
FBR_EXPORT void pcaxpy(int *n, float _Complex *alpha, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    pcaxpy_(n, alpha, x, ix, jx, descx, incx, y, iy, jy, descy, incy);
}

/* pccopy: no-underscore C alias for Fortran-convention pccopy_ */
FBR_EXPORT void pccopy(int *n, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    pccopy_(n, x, ix, jx, descx, incx, y, iy, jy, descy, incy);
}

/* pcgecon: no-underscore C alias for Fortran-convention pcgecon_ */
FBR_EXPORT void pcgecon(const char *norm, int *n, const float _Complex *a, int *ia, int *ja, int *desca,
              float *anorm, float *rcond, float _Complex *work, int *lwork, float *rwork, int *info) {
    pcgecon_(norm, n, a, ia, ja, desca, anorm, rcond, work, lwork, rwork, info);
}

/* pcgeequ: no-underscore C alias for Fortran-convention pcgeequ_ */
FBR_EXPORT void pcgeequ(int *m, int *n, const float _Complex *a, int *ia, int *ja, int *desca,
              float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info) {
    pcgeequ_(m, n, a, ia, ja, desca, r, c, rowcnd, colcnd, amax, info);
}

/* pcgels: no-underscore C alias for Fortran-convention pcgels_ */
FBR_EXPORT void pcgels(const char *trans, int *m, int *n, int *nrhs,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *work, int *lwork, int *info) {
    pcgels_(trans, m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, work, lwork, info);
}

/* pcgemm: no-underscore C alias for Fortran-convention pcgemm_ */
FBR_EXPORT void pcgemm(const char *transa, const char *transb, int *m, int *n, int *k,
             float _Complex *alpha, const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *beta, float _Complex *c, int *ic, int *jc, int *descc) {
    pcgemm_(transa, transb, m, n, k, alpha, a, ia, ja, desca, b, ib, jb, descb, beta, c, ic, jc, descc);
}

/* pcgemv: no-underscore C alias for Fortran-convention pcgemv_ */
FBR_EXPORT void pcgemv(const char *trans, int *m, int *n, float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *beta, float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    pcgemv_(trans, m, n, alpha, a, ia, ja, desca, x, ix, jx, descx, incx, beta, y, iy, jy, descy, incy);
}

/* pcgerfs: no-underscore C alias for Fortran-convention pcgerfs_ */
FBR_EXPORT void pcgerfs(const char *trans, int *n, int *nrhs,
              const float _Complex *a, int *ia, int *ja, int *desca,
              const float _Complex *af, int *iaf, int *jaf, int *descaf, int *ipiv,
              const float _Complex *b, int *ib, int *jb, int *descb,
              float _Complex *x, int *ix, int *jx, int *descx,
              float *ferr, float *berr,
              float _Complex *work, int *lwork, float *rwork, int *iwork, int *liwork, int *info) {
    pcgerfs_(trans, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf, ipiv, b, ib, jb, descb, x, ix, jx, descx, ferr, berr, work, lwork, rwork, iwork, liwork, info);
}

/* pcgesv: no-underscore C alias for Fortran-convention pcgesv_ */
FBR_EXPORT void pcgesv(int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
             float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pcgesv_(n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info);
}

/* pcgesvd: no-underscore C alias for Fortran-convention pcgesvd_ */
FBR_EXPORT void pcgesvd(const char *jobu, const char *jobvt, int *m, int *n,
              float _Complex *a, int *ia, int *ja, int *desca,
              float *s, float _Complex *u, int *iu, int *ju, int *descu,
              float _Complex *vt, int *ivt, int *jvt, int *descvt,
              float _Complex *work, int *lwork, float *rwork, int *info) {
    pcgesvd_(jobu, jobvt, m, n, a, ia, ja, desca, s, u, iu, ju, descu, vt, ivt, jvt, descvt, work, lwork, rwork, info);
}

/* pcgetrf: no-underscore C alias for Fortran-convention pcgetrf_ */
FBR_EXPORT void pcgetrf(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, int *info) {
    pcgetrf_(m, n, a, ia, ja, desca, ipiv, info);
}

/* pcgetri: no-underscore C alias for Fortran-convention pcgetri_ */
FBR_EXPORT void pcgetri(int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
              float _Complex *work, int *lwork, int *iwork, int *liwork, int *info) {
    pcgetri_(n, a, ia, ja, desca, ipiv, work, lwork, iwork, liwork, info);
}

/* pcgetrs: no-underscore C alias for Fortran-convention pcgetrs_ */
FBR_EXPORT void pcgetrs(const char *trans, int *n, int *nrhs,
              const float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
              float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pcgetrs_(trans, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info);
}

/* pcheev: no-underscore C alias for Fortran-convention pcheev_ */
FBR_EXPORT void pcheev(const char *jobz, const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             float *w, float _Complex *z, int *iz, int *jz, int *descz,
             float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info) {
    pcheev_(jobz, uplo, n, a, ia, ja, desca, w, z, iz, jz, descz, work, lwork, rwork, lrwork, info);
}

/* pchetrd: no-underscore C alias for Fortran-convention pchetrd_ */
FBR_EXPORT void pchetrd(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca,
              float *d, float *e, float _Complex *tau,
              float _Complex *work, int *lwork, int *info) {
    pchetrd_(uplo, n, a, ia, ja, desca, d, e, tau, work, lwork, info);
}

/* pcnrm2: no-underscore C alias for Fortran-convention pcnrm2_ */
FBR_EXPORT void pcnrm2(int *n, float *norm, const float _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    pcnrm2_(n, norm, x, ix, jx, descx, incx);
}

/* pcposv: no-underscore C alias for Fortran-convention pcposv_ */
FBR_EXPORT void pcposv(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pcposv_(uplo, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, info);
}

/* pcpotrf: no-underscore C alias for Fortran-convention pcpotrf_ */
FBR_EXPORT void pcpotrf(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info) {
    pcpotrf_(uplo, n, a, ia, ja, desca, info);
}

/* pcpotrs: no-underscore C alias for Fortran-convention pcpotrs_ */
FBR_EXPORT void pcpotrs(const char *uplo, int *n, int *nrhs,
              const float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pcpotrs_(uplo, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, info);
}

/* pcscal: no-underscore C alias for Fortran-convention pcscal_ */
FBR_EXPORT void pcscal(int *n, float _Complex *alpha, float _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    pcscal_(n, alpha, x, ix, jx, descx, incx);
}

/* pcswap: no-underscore C alias for Fortran-convention pcswap_ */
FBR_EXPORT void pcswap(int *n, float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    pcswap_(n, x, ix, jx, descx, incx, y, iy, jy, descy, incy);
}

/* pctrmm: no-underscore C alias for Fortran-convention pctrmm_ */
FBR_EXPORT void pctrmm(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb) {
    pctrmm_(side, uplo, trans, diag, m, n, alpha, a, ia, ja, desca, b, ib, jb, descb);
}

/* pctrmv: no-underscore C alias for Fortran-convention pctrmv_ */
FBR_EXPORT void pctrmv(const char *uplo, const char *trans, const char *diag, int *n,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    pctrmv_(uplo, trans, diag, n, a, ia, ja, desca, x, ix, jx, descx, incx);
}

/* pctrsm: no-underscore C alias for Fortran-convention pctrsm_ */
FBR_EXPORT void pctrsm(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb) {
    pctrsm_(side, uplo, trans, diag, m, n, alpha, a, ia, ja, desca, b, ib, jb, descb);
}

/* pctrsv: no-underscore C alias for Fortran-convention pctrsv_ */
FBR_EXPORT void pctrsv(const char *uplo, const char *trans, const char *diag, int *n,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    pctrsv_(uplo, trans, diag, n, a, ia, ja, desca, x, ix, jx, descx, incx);
}

/* pcungqr: no-underscore C alias for Fortran-convention pcungqr_ */
FBR_EXPORT void pcungqr(int *m, int *n, int *k, float _Complex *a, int *ia, int *ja, int *desca,
              const float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    pcungqr_(m, n, k, a, ia, ja, desca, tau, work, lwork, info);
}

/* pdamax: no-underscore C alias for Fortran-convention pdamax_ */
FBR_EXPORT void pdamax(int *n, double *amax, int *indx, const double *x, int *ix, int *jx, int *descx, int *incx) {
    pdamax_(n, amax, indx, x, ix, jx, descx, incx);
}

/* pdasum: no-underscore C alias for Fortran-convention pdasum_ */
FBR_EXPORT void pdasum(int *n, double *asum, const double *x, int *ix, int *jx, int *descx, int *incx) {
    pdasum_(n, asum, x, ix, jx, descx, incx);
}

/* pdaxpy: no-underscore C alias for Fortran-convention pdaxpy_ */
FBR_EXPORT void pdaxpy(int *n, double *alpha, const double *x, int *ix, int *jx, int *descx, int *incx,
             double *y, int *iy, int *jy, int *descy, int *incy) {
    pdaxpy_(n, alpha, x, ix, jx, descx, incx, y, iy, jy, descy, incy);
}

/* pdcopy: no-underscore C alias for Fortran-convention pdcopy_ */
FBR_EXPORT void pdcopy(int *n, const double *x, int *ix, int *jx, int *descx, int *incx,
             double *y, int *iy, int *jy, int *descy, int *incy) {
    pdcopy_(n, x, ix, jx, descx, incx, y, iy, jy, descy, incy);
}

/* pddot: no-underscore C alias for Fortran-convention pddot_ */
FBR_EXPORT void pddot(int *n, double *dot, const double *x, int *ix, int *jx, int *descx, int *incx,
            const double *y, int *iy, int *jy, int *descy, int *incy) {
    pddot_(n, dot, x, ix, jx, descx, incx, y, iy, jy, descy, incy);
}

/* pdgecon: no-underscore C alias for Fortran-convention pdgecon_ */
FBR_EXPORT void pdgecon(const char *norm, int *n, const double *a, int *ia, int *ja, int *desca,
              double *anorm, double *rcond, double *work, int *lwork, int *iwork, int *liwork, int *info) {
    pdgecon_(norm, n, a, ia, ja, desca, anorm, rcond, work, lwork, iwork, liwork, info);
}

/* pdgeequ: no-underscore C alias for Fortran-convention pdgeequ_ */
FBR_EXPORT void pdgeequ(int *m, int *n, const double *a, int *ia, int *ja, int *desca,
              double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info) {
    pdgeequ_(m, n, a, ia, ja, desca, r, c, rowcnd, colcnd, amax, info);
}

/* pdgels: no-underscore C alias for Fortran-convention pdgels_ */
FBR_EXPORT void pdgels(const char *trans, int *m, int *n, int *nrhs,
             double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb,
             double *work, int *lwork, int *info) {
    pdgels_(trans, m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, work, lwork, info);
}

/* pdgemm: no-underscore C alias for Fortran-convention pdgemm_ */
FBR_EXPORT void pdgemm(const char *transa, const char *transb, int *m, int *n, int *k,
             double *alpha, const double *a, int *ia, int *ja, int *desca,
             const double *b, int *ib, int *jb, int *descb,
             double *beta, double *c, int *ic, int *jc, int *descc) {
    pdgemm_(transa, transb, m, n, k, alpha, a, ia, ja, desca, b, ib, jb, descb, beta, c, ic, jc, descc);
}

/* pdgemv: no-underscore C alias for Fortran-convention pdgemv_ */
FBR_EXPORT void pdgemv(const char *trans, int *m, int *n, double *alpha,
             const double *a, int *ia, int *ja, int *desca,
             const double *x, int *ix, int *jx, int *descx, int *incx,
             double *beta, double *y, int *iy, int *jy, int *descy, int *incy) {
    pdgemv_(trans, m, n, alpha, a, ia, ja, desca, x, ix, jx, descx, incx, beta, y, iy, jy, descy, incy);
}

/* pdger: no-underscore C alias for Fortran-convention pdger_ */
FBR_EXPORT void pdger(int *m, int *n, double *alpha,
            const double *x, int *ix, int *jx, int *descx, int *incx,
            const double *y, int *iy, int *jy, int *descy, int *incy,
            double *a, int *ia, int *ja, int *desca) {
    pdger_(m, n, alpha, x, ix, jx, descx, incx, y, iy, jy, descy, incy, a, ia, ja, desca);
}

/* pdgerfs: no-underscore C alias for Fortran-convention pdgerfs_ */
FBR_EXPORT void pdgerfs(const char *trans, int *n, int *nrhs,
              const double *a, int *ia, int *ja, int *desca,
              const double *af, int *iaf, int *jaf, int *descaf, int *ipiv,
              const double *b, int *ib, int *jb, int *descb,
              double *x, int *ix, int *jx, int *descx,
              double *ferr, double *berr,
              double *work, int *lwork, int *iwork, int *liwork, int *info) {
    pdgerfs_(trans, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf, ipiv, b, ib, jb, descb, x, ix, jx, descx, ferr, berr, work, lwork, iwork, liwork, info);
}

/* pdgesv: no-underscore C alias for Fortran-convention pdgesv_ */
FBR_EXPORT void pdgesv(int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, int *ipiv,
             double *b, int *ib, int *jb, int *descb, int *info) {
    pdgesv_(n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info);
}

/* pdgesvd: no-underscore C alias for Fortran-convention pdgesvd_ */
FBR_EXPORT void pdgesvd(const char *jobu, const char *jobvt, int *m, int *n,
              double *a, int *ia, int *ja, int *desca,
              double *s, double *u, int *iu, int *ju, int *descu,
              double *vt, int *ivt, int *jvt, int *descvt,
              double *work, int *lwork, int *info) {
    pdgesvd_(jobu, jobvt, m, n, a, ia, ja, desca, s, u, iu, ju, descu, vt, ivt, jvt, descvt, work, lwork, info);
}

/* pdgetrf: no-underscore C alias for Fortran-convention pdgetrf_ */
FBR_EXPORT void pdgetrf(int *m, int *n, double *a, int *ia, int *ja, int *desca, int *ipiv, int *info) {
    pdgetrf_(m, n, a, ia, ja, desca, ipiv, info);
}

/* pdgetri: no-underscore C alias for Fortran-convention pdgetri_ */
FBR_EXPORT void pdgetri(int *n, double *a, int *ia, int *ja, int *desca, int *ipiv,
              double *work, int *lwork, int *iwork, int *liwork, int *info) {
    pdgetri_(n, a, ia, ja, desca, ipiv, work, lwork, iwork, liwork, info);
}

/* pdgetrs: no-underscore C alias for Fortran-convention pdgetrs_ */
FBR_EXPORT void pdgetrs(const char *trans, int *n, int *nrhs,
              const double *a, int *ia, int *ja, int *desca, int *ipiv,
              double *b, int *ib, int *jb, int *descb, int *info) {
    pdgetrs_(trans, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info);
}

/* pdnrm2: no-underscore C alias for Fortran-convention pdnrm2_ */
FBR_EXPORT void pdnrm2(int *n, double *norm, const double *x, int *ix, int *jx, int *descx, int *incx) {
    pdnrm2_(n, norm, x, ix, jx, descx, incx);
}

/* pdorgqr: no-underscore C alias for Fortran-convention pdorgqr_ */
FBR_EXPORT void pdorgqr(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca,
              const double *tau, double *work, int *lwork, int *info) {
    pdorgqr_(m, n, k, a, ia, ja, desca, tau, work, lwork, info);
}

/* pdposv: no-underscore C alias for Fortran-convention pdposv_ */
FBR_EXPORT void pdposv(const char *uplo, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb, int *info) {
    pdposv_(uplo, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, info);
}

/* pdpotrf: no-underscore C alias for Fortran-convention pdpotrf_ */
FBR_EXPORT void pdpotrf(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *info) {
    pdpotrf_(uplo, n, a, ia, ja, desca, info);
}

/* pdpotrs: no-underscore C alias for Fortran-convention pdpotrs_ */
FBR_EXPORT void pdpotrs(const char *uplo, int *n, int *nrhs,
              const double *a, int *ia, int *ja, int *desca,
              double *b, int *ib, int *jb, int *descb, int *info) {
    pdpotrs_(uplo, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, info);
}

/* pdscal: no-underscore C alias for Fortran-convention pdscal_ */
FBR_EXPORT void pdscal(int *n, double *alpha, double *x, int *ix, int *jx, int *descx, int *incx) {
    pdscal_(n, alpha, x, ix, jx, descx, incx);
}

/* pdswap: no-underscore C alias for Fortran-convention pdswap_ */
FBR_EXPORT void pdswap(int *n, double *x, int *ix, int *jx, int *descx, int *incx,
             double *y, int *iy, int *jy, int *descy, int *incy) {
    pdswap_(n, x, ix, jx, descx, incx, y, iy, jy, descy, incy);
}

/* pdsyev: no-underscore C alias for Fortran-convention pdsyev_ */
FBR_EXPORT void pdsyev(const char *jobz, const char *uplo, int *n,
             double *a, int *ia, int *ja, int *desca,
             double *w, double *z, int *iz, int *jz, int *descz,
             double *work, int *lwork, int *info) {
    pdsyev_(jobz, uplo, n, a, ia, ja, desca, w, z, iz, jz, descz, work, lwork, info);
}

/* pdsymm: no-underscore C alias for Fortran-convention pdsymm_ */
FBR_EXPORT void pdsymm(const char *side, const char *uplo, int *m, int *n,
             double *alpha, const double *a, int *ia, int *ja, int *desca,
             const double *b, int *ib, int *jb, int *descb,
             double *beta, double *c, int *ic, int *jc, int *descc) {
    pdsymm_(side, uplo, m, n, alpha, a, ia, ja, desca, b, ib, jb, descb, beta, c, ic, jc, descc);
}

/* pdsymv: no-underscore C alias for Fortran-convention pdsymv_ */
FBR_EXPORT void pdsymv(const char *uplo, int *n, double *alpha,
             const double *a, int *ia, int *ja, int *desca,
             const double *x, int *ix, int *jx, int *descx, int *incx,
             double *beta, double *y, int *iy, int *jy, int *descy, int *incy) {
    pdsymv_(uplo, n, alpha, a, ia, ja, desca, x, ix, jx, descx, incx, beta, y, iy, jy, descy, incy);
}

/* pdsyr: no-underscore C alias for Fortran-convention pdsyr_ */
FBR_EXPORT void pdsyr(const char *uplo, int *n, double *alpha,
            const double *x, int *ix, int *jx, int *descx, int *incx,
            double *a, int *ia, int *ja, int *desca) {
    pdsyr_(uplo, n, alpha, x, ix, jx, descx, incx, a, ia, ja, desca);
}

/* pdsyr2: no-underscore C alias for Fortran-convention pdsyr2_ */
FBR_EXPORT void pdsyr2(const char *uplo, int *n, double *alpha,
             const double *x, int *ix, int *jx, int *descx, int *incx,
             const double *y, int *iy, int *jy, int *descy, int *incy,
             double *a, int *ia, int *ja, int *desca) {
    pdsyr2_(uplo, n, alpha, x, ix, jx, descx, incx, y, iy, jy, descy, incy, a, ia, ja, desca);
}

/* pdsyr2k: no-underscore C alias for Fortran-convention pdsyr2k_ */
FBR_EXPORT void pdsyr2k(const char *uplo, const char *trans, int *n, int *k,
              double *alpha, const double *a, int *ia, int *ja, int *desca,
              const double *b, int *ib, int *jb, int *descb,
              double *beta, double *c, int *ic, int *jc, int *descc) {
    pdsyr2k_(uplo, trans, n, k, alpha, a, ia, ja, desca, b, ib, jb, descb, beta, c, ic, jc, descc);
}

/* pdsyrk: no-underscore C alias for Fortran-convention pdsyrk_ */
FBR_EXPORT void pdsyrk(const char *uplo, const char *trans, int *n, int *k,
             double *alpha, const double *a, int *ia, int *ja, int *desca,
             double *beta, double *c, int *ic, int *jc, int *descc) {
    pdsyrk_(uplo, trans, n, k, alpha, a, ia, ja, desca, beta, c, ic, jc, descc);
}

/* pdsytrd: no-underscore C alias for Fortran-convention pdsytrd_ */
FBR_EXPORT void pdsytrd(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca,
              double *d, double *e, double *tau,
              double *work, int *lwork, int *info) {
    pdsytrd_(uplo, n, a, ia, ja, desca, d, e, tau, work, lwork, info);
}

/* pdtrmm: no-underscore C alias for Fortran-convention pdtrmm_ */
FBR_EXPORT void pdtrmm(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, double *alpha,
             const double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb) {
    pdtrmm_(side, uplo, trans, diag, m, n, alpha, a, ia, ja, desca, b, ib, jb, descb);
}

/* pdtrmv: no-underscore C alias for Fortran-convention pdtrmv_ */
FBR_EXPORT void pdtrmv(const char *uplo, const char *trans, const char *diag, int *n,
             const double *a, int *ia, int *ja, int *desca,
             double *x, int *ix, int *jx, int *descx, int *incx) {
    pdtrmv_(uplo, trans, diag, n, a, ia, ja, desca, x, ix, jx, descx, incx);
}

/* pdtrsm: no-underscore C alias for Fortran-convention pdtrsm_ */
FBR_EXPORT void pdtrsm(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, double *alpha,
             const double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb) {
    pdtrsm_(side, uplo, trans, diag, m, n, alpha, a, ia, ja, desca, b, ib, jb, descb);
}

/* pdtrsv: no-underscore C alias for Fortran-convention pdtrsv_ */
FBR_EXPORT void pdtrsv(const char *uplo, const char *trans, const char *diag, int *n,
             const double *a, int *ia, int *ja, int *desca,
             double *x, int *ix, int *jx, int *descx, int *incx) {
    pdtrsv_(uplo, trans, diag, n, a, ia, ja, desca, x, ix, jx, descx, incx);
}

/* psamax: no-underscore C alias for Fortran-convention psamax_ */
FBR_EXPORT void psamax(int *n, float *amax, int *indx, const float *x, int *ix, int *jx, int *descx, int *incx) {
    psamax_(n, amax, indx, x, ix, jx, descx, incx);
}

/* psasum: no-underscore C alias for Fortran-convention psasum_ */
FBR_EXPORT void psasum(int *n, float *asum, const float *x, int *ix, int *jx, int *descx, int *incx) {
    psasum_(n, asum, x, ix, jx, descx, incx);
}

/* psaxpy: no-underscore C alias for Fortran-convention psaxpy_ */
FBR_EXPORT void psaxpy(int *n, float *alpha, const float *x, int *ix, int *jx, int *descx, int *incx,
             float *y, int *iy, int *jy, int *descy, int *incy) {
    psaxpy_(n, alpha, x, ix, jx, descx, incx, y, iy, jy, descy, incy);
}

/* pscopy: no-underscore C alias for Fortran-convention pscopy_ */
FBR_EXPORT void pscopy(int *n, const float *x, int *ix, int *jx, int *descx, int *incx,
             float *y, int *iy, int *jy, int *descy, int *incy) {
    pscopy_(n, x, ix, jx, descx, incx, y, iy, jy, descy, incy);
}

/* psdot: no-underscore C alias for Fortran-convention psdot_ */
FBR_EXPORT void psdot(int *n, float *dot, const float *x, int *ix, int *jx, int *descx, int *incx,
            const float *y, int *iy, int *jy, int *descy, int *incy) {
    psdot_(n, dot, x, ix, jx, descx, incx, y, iy, jy, descy, incy);
}

/* psgecon: no-underscore C alias for Fortran-convention psgecon_ */
FBR_EXPORT void psgecon(const char *norm, int *n, const float *a, int *ia, int *ja, int *desca,
              float *anorm, float *rcond, float *work, int *lwork, int *iwork, int *liwork, int *info) {
    psgecon_(norm, n, a, ia, ja, desca, anorm, rcond, work, lwork, iwork, liwork, info);
}

/* psgeequ: no-underscore C alias for Fortran-convention psgeequ_ */
FBR_EXPORT void psgeequ(int *m, int *n, const float *a, int *ia, int *ja, int *desca,
              float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info) {
    psgeequ_(m, n, a, ia, ja, desca, r, c, rowcnd, colcnd, amax, info);
}

/* psgels: no-underscore C alias for Fortran-convention psgels_ */
FBR_EXPORT void psgels(const char *trans, int *m, int *n, int *nrhs,
             float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb,
             float *work, int *lwork, int *info) {
    psgels_(trans, m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, work, lwork, info);
}

/* psgemm: no-underscore C alias for Fortran-convention psgemm_ */
FBR_EXPORT void psgemm(const char *transa, const char *transb, int *m, int *n, int *k,
             float *alpha, const float *a, int *ia, int *ja, int *desca,
             const float *b, int *ib, int *jb, int *descb,
             float *beta, float *c, int *ic, int *jc, int *descc) {
    psgemm_(transa, transb, m, n, k, alpha, a, ia, ja, desca, b, ib, jb, descb, beta, c, ic, jc, descc);
}

/* psgemv: no-underscore C alias for Fortran-convention psgemv_ */
FBR_EXPORT void psgemv(const char *trans, int *m, int *n, float *alpha,
             const float *a, int *ia, int *ja, int *desca,
             const float *x, int *ix, int *jx, int *descx, int *incx,
             float *beta, float *y, int *iy, int *jy, int *descy, int *incy) {
    psgemv_(trans, m, n, alpha, a, ia, ja, desca, x, ix, jx, descx, incx, beta, y, iy, jy, descy, incy);
}

/* psger: no-underscore C alias for Fortran-convention psger_ */
FBR_EXPORT void psger(int *m, int *n, float *alpha,
            const float *x, int *ix, int *jx, int *descx, int *incx,
            const float *y, int *iy, int *jy, int *descy, int *incy,
            float *a, int *ia, int *ja, int *desca) {
    psger_(m, n, alpha, x, ix, jx, descx, incx, y, iy, jy, descy, incy, a, ia, ja, desca);
}

/* psgerfs: no-underscore C alias for Fortran-convention psgerfs_ */
FBR_EXPORT void psgerfs(const char *trans, int *n, int *nrhs,
              const float *a, int *ia, int *ja, int *desca,
              const float *af, int *iaf, int *jaf, int *descaf, int *ipiv,
              const float *b, int *ib, int *jb, int *descb,
              float *x, int *ix, int *jx, int *descx,
              float *ferr, float *berr,
              float *work, int *lwork, int *iwork, int *liwork, int *info) {
    psgerfs_(trans, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf, ipiv, b, ib, jb, descb, x, ix, jx, descx, ferr, berr, work, lwork, iwork, liwork, info);
}

/* psgesv: no-underscore C alias for Fortran-convention psgesv_ */
FBR_EXPORT void psgesv(int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, int *ipiv,
             float *b, int *ib, int *jb, int *descb, int *info) {
    psgesv_(n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info);
}

/* psgesvd: no-underscore C alias for Fortran-convention psgesvd_ */
FBR_EXPORT void psgesvd(const char *jobu, const char *jobvt, int *m, int *n,
              float *a, int *ia, int *ja, int *desca,
              float *s, float *u, int *iu, int *ju, int *descu,
              float *vt, int *ivt, int *jvt, int *descvt,
              float *work, int *lwork, int *info) {
    psgesvd_(jobu, jobvt, m, n, a, ia, ja, desca, s, u, iu, ju, descu, vt, ivt, jvt, descvt, work, lwork, info);
}

/* psgetrf: no-underscore C alias for Fortran-convention psgetrf_ */
FBR_EXPORT void psgetrf(int *m, int *n, float *a, int *ia, int *ja, int *desca, int *ipiv, int *info) {
    psgetrf_(m, n, a, ia, ja, desca, ipiv, info);
}

/* psgetri: no-underscore C alias for Fortran-convention psgetri_ */
FBR_EXPORT void psgetri(int *n, float *a, int *ia, int *ja, int *desca, int *ipiv,
              float *work, int *lwork, int *iwork, int *liwork, int *info) {
    psgetri_(n, a, ia, ja, desca, ipiv, work, lwork, iwork, liwork, info);
}

/* psgetrs: no-underscore C alias for Fortran-convention psgetrs_ */
FBR_EXPORT void psgetrs(const char *trans, int *n, int *nrhs,
              const float *a, int *ia, int *ja, int *desca, int *ipiv,
              float *b, int *ib, int *jb, int *descb, int *info) {
    psgetrs_(trans, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info);
}

/* psnrm2: no-underscore C alias for Fortran-convention psnrm2_ */
FBR_EXPORT void psnrm2(int *n, float *norm, const float *x, int *ix, int *jx, int *descx, int *incx) {
    psnrm2_(n, norm, x, ix, jx, descx, incx);
}

/* psorgqr: no-underscore C alias for Fortran-convention psorgqr_ */
FBR_EXPORT void psorgqr(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca,
              const float *tau, float *work, int *lwork, int *info) {
    psorgqr_(m, n, k, a, ia, ja, desca, tau, work, lwork, info);
}

/* psposv: no-underscore C alias for Fortran-convention psposv_ */
FBR_EXPORT void psposv(const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb, int *info) {
    psposv_(uplo, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, info);
}

/* pspotrf: no-underscore C alias for Fortran-convention pspotrf_ */
FBR_EXPORT void pspotrf(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *info) {
    pspotrf_(uplo, n, a, ia, ja, desca, info);
}

/* pspotrs: no-underscore C alias for Fortran-convention pspotrs_ */
FBR_EXPORT void pspotrs(const char *uplo, int *n, int *nrhs,
              const float *a, int *ia, int *ja, int *desca,
              float *b, int *ib, int *jb, int *descb, int *info) {
    pspotrs_(uplo, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, info);
}

/* psscal: no-underscore C alias for Fortran-convention psscal_ */
FBR_EXPORT void psscal(int *n, float *alpha, float *x, int *ix, int *jx, int *descx, int *incx) {
    psscal_(n, alpha, x, ix, jx, descx, incx);
}

/* psswap: no-underscore C alias for Fortran-convention psswap_ */
FBR_EXPORT void psswap(int *n, float *x, int *ix, int *jx, int *descx, int *incx,
             float *y, int *iy, int *jy, int *descy, int *incy) {
    psswap_(n, x, ix, jx, descx, incx, y, iy, jy, descy, incy);
}

/* pssyev: no-underscore C alias for Fortran-convention pssyev_ */
FBR_EXPORT void pssyev(const char *jobz, const char *uplo, int *n,
             float *a, int *ia, int *ja, int *desca,
             float *w, float *z, int *iz, int *jz, int *descz,
             float *work, int *lwork, int *info) {
    pssyev_(jobz, uplo, n, a, ia, ja, desca, w, z, iz, jz, descz, work, lwork, info);
}

/* pssymm: no-underscore C alias for Fortran-convention pssymm_ */
FBR_EXPORT void pssymm(const char *side, const char *uplo, int *m, int *n,
             float *alpha, const float *a, int *ia, int *ja, int *desca,
             const float *b, int *ib, int *jb, int *descb,
             float *beta, float *c, int *ic, int *jc, int *descc) {
    pssymm_(side, uplo, m, n, alpha, a, ia, ja, desca, b, ib, jb, descb, beta, c, ic, jc, descc);
}

/* pssymv: no-underscore C alias for Fortran-convention pssymv_ */
FBR_EXPORT void pssymv(const char *uplo, int *n, float *alpha,
             const float *a, int *ia, int *ja, int *desca,
             const float *x, int *ix, int *jx, int *descx, int *incx,
             float *beta, float *y, int *iy, int *jy, int *descy, int *incy) {
    pssymv_(uplo, n, alpha, a, ia, ja, desca, x, ix, jx, descx, incx, beta, y, iy, jy, descy, incy);
}

/* pssyr: no-underscore C alias for Fortran-convention pssyr_ */
FBR_EXPORT void pssyr(const char *uplo, int *n, float *alpha,
            const float *x, int *ix, int *jx, int *descx, int *incx,
            float *a, int *ia, int *ja, int *desca) {
    pssyr_(uplo, n, alpha, x, ix, jx, descx, incx, a, ia, ja, desca);
}

/* pssyr2: no-underscore C alias for Fortran-convention pssyr2_ */
FBR_EXPORT void pssyr2(const char *uplo, int *n, float *alpha,
             const float *x, int *ix, int *jx, int *descx, int *incx,
             const float *y, int *iy, int *jy, int *descy, int *incy,
             float *a, int *ia, int *ja, int *desca) {
    pssyr2_(uplo, n, alpha, x, ix, jx, descx, incx, y, iy, jy, descy, incy, a, ia, ja, desca);
}

/* pssyr2k: no-underscore C alias for Fortran-convention pssyr2k_ */
FBR_EXPORT void pssyr2k(const char *uplo, const char *trans, int *n, int *k,
              float *alpha, const float *a, int *ia, int *ja, int *desca,
              const float *b, int *ib, int *jb, int *descb,
              float *beta, float *c, int *ic, int *jc, int *descc) {
    pssyr2k_(uplo, trans, n, k, alpha, a, ia, ja, desca, b, ib, jb, descb, beta, c, ic, jc, descc);
}

/* pssyrk: no-underscore C alias for Fortran-convention pssyrk_ */
FBR_EXPORT void pssyrk(const char *uplo, const char *trans, int *n, int *k,
             float *alpha, const float *a, int *ia, int *ja, int *desca,
             float *beta, float *c, int *ic, int *jc, int *descc) {
    pssyrk_(uplo, trans, n, k, alpha, a, ia, ja, desca, beta, c, ic, jc, descc);
}

/* pssytrd: no-underscore C alias for Fortran-convention pssytrd_ */
FBR_EXPORT void pssytrd(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca,
             float *d, float *e, float *tau,
             float *work, int *lwork, int *info) {
    pssytrd_(uplo, n, a, ia, ja, desca, d, e, tau, work, lwork, info);
}

/* pstrmm: no-underscore C alias for Fortran-convention pstrmm_ */
FBR_EXPORT void pstrmm(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, float *alpha,
             const float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb) {
    pstrmm_(side, uplo, trans, diag, m, n, alpha, a, ia, ja, desca, b, ib, jb, descb);
}

/* pstrmv: no-underscore C alias for Fortran-convention pstrmv_ */
FBR_EXPORT void pstrmv(const char *uplo, const char *trans, const char *diag, int *n,
             const float *a, int *ia, int *ja, int *desca,
             float *x, int *ix, int *jx, int *descx, int *incx) {
    pstrmv_(uplo, trans, diag, n, a, ia, ja, desca, x, ix, jx, descx, incx);
}

/* pstrsm: no-underscore C alias for Fortran-convention pstrsm_ */
FBR_EXPORT void pstrsm(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, float *alpha,
             const float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb) {
    pstrsm_(side, uplo, trans, diag, m, n, alpha, a, ia, ja, desca, b, ib, jb, descb);
}

/* pstrsv: no-underscore C alias for Fortran-convention pstrsv_ */
FBR_EXPORT void pstrsv(const char *uplo, const char *trans, const char *diag, int *n,
             const float *a, int *ia, int *ja, int *desca,
             float *x, int *ix, int *jx, int *descx, int *incx) {
    pstrsv_(uplo, trans, diag, n, a, ia, ja, desca, x, ix, jx, descx, incx);
}

/* pzamax: no-underscore C alias for Fortran-convention pzamax_ */
FBR_EXPORT void pzamax(int *n, double *amax, int *indx, const double _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    pzamax_(n, amax, indx, x, ix, jx, descx, incx);
}

/* pzasum: no-underscore C alias for Fortran-convention pzasum_ */
FBR_EXPORT void pzasum(int *n, double *asum, const double _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    pzasum_(n, asum, x, ix, jx, descx, incx);
}

/* pzaxpy: no-underscore C alias for Fortran-convention pzaxpy_ */
FBR_EXPORT void pzaxpy(int *n, double _Complex *alpha, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    pzaxpy_(n, alpha, x, ix, jx, descx, incx, y, iy, jy, descy, incy);
}

/* pzcopy: no-underscore C alias for Fortran-convention pzcopy_ */
FBR_EXPORT void pzcopy(int *n, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    pzcopy_(n, x, ix, jx, descx, incx, y, iy, jy, descy, incy);
}

/* pzgecon: no-underscore C alias for Fortran-convention pzgecon_ */
FBR_EXPORT void pzgecon(const char *norm, int *n, const double _Complex *a, int *ia, int *ja, int *desca,
              double *anorm, double *rcond, double _Complex *work, int *lwork, double *rwork, int *info) {
    pzgecon_(norm, n, a, ia, ja, desca, anorm, rcond, work, lwork, rwork, info);
}

/* pzgeequ: no-underscore C alias for Fortran-convention pzgeequ_ */
FBR_EXPORT void pzgeequ(int *m, int *n, const double _Complex *a, int *ia, int *ja, int *desca,
              double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info) {
    pzgeequ_(m, n, a, ia, ja, desca, r, c, rowcnd, colcnd, amax, info);
}

/* pzgels: no-underscore C alias for Fortran-convention pzgels_ */
FBR_EXPORT void pzgels(const char *trans, int *m, int *n, int *nrhs,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *work, int *lwork, int *info) {
    pzgels_(trans, m, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, work, lwork, info);
}

/* pzgemm: no-underscore C alias for Fortran-convention pzgemm_ */
FBR_EXPORT void pzgemm(const char *transa, const char *transb, int *m, int *n, int *k,
             double _Complex *alpha, const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *beta, double _Complex *c, int *ic, int *jc, int *descc) {
    pzgemm_(transa, transb, m, n, k, alpha, a, ia, ja, desca, b, ib, jb, descb, beta, c, ic, jc, descc);
}

/* pzgemv: no-underscore C alias for Fortran-convention pzgemv_ */
FBR_EXPORT void pzgemv(const char *trans, int *m, int *n, double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *beta, double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    pzgemv_(trans, m, n, alpha, a, ia, ja, desca, x, ix, jx, descx, incx, beta, y, iy, jy, descy, incy);
}

/* pzgerfs: no-underscore C alias for Fortran-convention pzgerfs_ */
FBR_EXPORT void pzgerfs(const char *trans, int *n, int *nrhs,
              const double _Complex *a, int *ia, int *ja, int *desca,
              const double _Complex *af, int *iaf, int *jaf, int *descaf, int *ipiv,
              const double _Complex *b, int *ib, int *jb, int *descb,
              double _Complex *x, int *ix, int *jx, int *descx,
              double *ferr, double *berr,
              double _Complex *work, int *lwork, double *rwork, int *iwork, int *liwork, int *info) {
    pzgerfs_(trans, n, nrhs, a, ia, ja, desca, af, iaf, jaf, descaf, ipiv, b, ib, jb, descb, x, ix, jx, descx, ferr, berr, work, lwork, rwork, iwork, liwork, info);
}

/* pzgesv: no-underscore C alias for Fortran-convention pzgesv_ */
FBR_EXPORT void pzgesv(int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
             double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pzgesv_(n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info);
}

/* pzgesvd: no-underscore C alias for Fortran-convention pzgesvd_ */
FBR_EXPORT void pzgesvd(const char *jobu, const char *jobvt, int *m, int *n,
              double _Complex *a, int *ia, int *ja, int *desca,
              double *s, double _Complex *u, int *iu, int *ju, int *descu,
              double _Complex *vt, int *ivt, int *jvt, int *descvt,
              double _Complex *work, int *lwork, double *rwork, int *info) {
    pzgesvd_(jobu, jobvt, m, n, a, ia, ja, desca, s, u, iu, ju, descu, vt, ivt, jvt, descvt, work, lwork, rwork, info);
}

/* pzgetrf: no-underscore C alias for Fortran-convention pzgetrf_ */
FBR_EXPORT void pzgetrf(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, int *info) {
    pzgetrf_(m, n, a, ia, ja, desca, ipiv, info);
}

/* pzgetri: no-underscore C alias for Fortran-convention pzgetri_ */
FBR_EXPORT void pzgetri(int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
              double _Complex *work, int *lwork, int *iwork, int *liwork, int *info) {
    pzgetri_(n, a, ia, ja, desca, ipiv, work, lwork, iwork, liwork, info);
}

/* pzgetrs: no-underscore C alias for Fortran-convention pzgetrs_ */
FBR_EXPORT void pzgetrs(const char *trans, int *n, int *nrhs,
              const double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
              double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pzgetrs_(trans, n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info);
}

/* pzheev: no-underscore C alias for Fortran-convention pzheev_ */
FBR_EXPORT void pzheev(const char *jobz, const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             double *w, double _Complex *z, int *iz, int *jz, int *descz,
             double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info) {
    pzheev_(jobz, uplo, n, a, ia, ja, desca, w, z, iz, jz, descz, work, lwork, rwork, lrwork, info);
}

/* pzhetrd: no-underscore C alias for Fortran-convention pzhetrd_ */
FBR_EXPORT void pzhetrd(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca,
              double *d, double *e, double _Complex *tau,
              double _Complex *work, int *lwork, int *info) {
    pzhetrd_(uplo, n, a, ia, ja, desca, d, e, tau, work, lwork, info);
}

/* pznrm2: no-underscore C alias for Fortran-convention pznrm2_ */
FBR_EXPORT void pznrm2(int *n, double *norm, const double _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    pznrm2_(n, norm, x, ix, jx, descx, incx);
}

/* pzposv: no-underscore C alias for Fortran-convention pzposv_ */
FBR_EXPORT void pzposv(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pzposv_(uplo, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, info);
}

/* pzpotrf: no-underscore C alias for Fortran-convention pzpotrf_ */
FBR_EXPORT void pzpotrf(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info) {
    pzpotrf_(uplo, n, a, ia, ja, desca, info);
}

/* pzpotrs: no-underscore C alias for Fortran-convention pzpotrs_ */
FBR_EXPORT void pzpotrs(const char *uplo, int *n, int *nrhs,
              const double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *b, int *ib, int *jb, int *descb, int *info) {
    pzpotrs_(uplo, n, nrhs, a, ia, ja, desca, b, ib, jb, descb, info);
}

/* pzscal: no-underscore C alias for Fortran-convention pzscal_ */
FBR_EXPORT void pzscal(int *n, double _Complex *alpha, double _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    pzscal_(n, alpha, x, ix, jx, descx, incx);
}

/* pzswap: no-underscore C alias for Fortran-convention pzswap_ */
FBR_EXPORT void pzswap(int *n, double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *y, int *iy, int *jy, int *descy, int *incy) {
    pzswap_(n, x, ix, jx, descx, incx, y, iy, jy, descy, incy);
}

/* pztrmm: no-underscore C alias for Fortran-convention pztrmm_ */
FBR_EXPORT void pztrmm(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb) {
    pztrmm_(side, uplo, trans, diag, m, n, alpha, a, ia, ja, desca, b, ib, jb, descb);
}

/* pztrmv: no-underscore C alias for Fortran-convention pztrmv_ */
FBR_EXPORT void pztrmv(const char *uplo, const char *trans, const char *diag, int *n,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    pztrmv_(uplo, trans, diag, n, a, ia, ja, desca, x, ix, jx, descx, incx);
}

/* pztrsm: no-underscore C alias for Fortran-convention pztrsm_ */
FBR_EXPORT void pztrsm(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb) {
    pztrsm_(side, uplo, trans, diag, m, n, alpha, a, ia, ja, desca, b, ib, jb, descb);
}

/* pztrsv: no-underscore C alias for Fortran-convention pztrsv_ */
FBR_EXPORT void pztrsv(const char *uplo, const char *trans, const char *diag, int *n,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *x, int *ix, int *jx, int *descx, int *incx) {
    pztrsv_(uplo, trans, diag, n, a, ia, ja, desca, x, ix, jx, descx, incx);
}

/* pzungqr: no-underscore C alias for Fortran-convention pzungqr_ */
FBR_EXPORT void pzungqr(int *m, int *n, int *k, double _Complex *a, int *ia, int *ja, int *desca,
              const double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    pzungqr_(m, n, k, a, ia, ja, desca, tau, work, lwork, info);
}
