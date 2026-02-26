/**
 * scalapack_reference.h — ScaLAPACK Reference API
 * 
 * Single-node reference implementation of ScaLAPACK distributed linear algebra.
 * This mirrors the ScaLAPACK API but operates on local arrays without MPI.
 * 
 * Total operations: ~588
 * - PBLAS: 168 operations (Level 1/2/3)
 * - Drivers: 124 operations
 * - Computational: 224 operations
 * - Auxiliary: 72 operations
 * 
 * Naming Convention: p{s|d|c|z}{operation}
 *   p = parallel (ScaLAPACK prefix)
 *   s = float, d = double, c = float _Complex, z = double _Complex
 * 
 * Reference Behavior:
 * - Single process (no MPI), context parameters ignored
 * - 2D block-cyclic layout collapsed to standard column-major
 * - Process grid (nprow × npcol) treated as 1×1
 * - Descriptor arrays parsed but not used for actual distribution
 * 
 * Descriptor Format (DESC): 9-element array
 *   DESC[0] = DTYPE (matrix type, always 1 for dense)
 *   DESC[1] = CTXT (BLACS context, ignored)
 *   DESC[2] = M (global rows)
 *   DESC[3] = N (global columns)
 *   DESC[4] = MB (row block size, ignored)
 *   DESC[5] = NB (column block size, ignored)
 *   DESC[6] = RSRC (process row owning first row, always 0)
 *   DESC[7] = CSRC (process column owning first column, always 0)
 *   DESC[8] = LLD (local leading dimension)
 */

#ifndef SCALAPACK_REFERENCE_H
#define SCALAPACK_REFERENCE_H

#include "blas_attributes.h"
#include "blas_c23.h"
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * BLACS Context Management (no-op for single-process reference)
 * ========================================================================= */

/** Initialize BLACS context (no-op) */
void blacs_get_(int *icontxt, int *what, int *val);
void blacs_gridinit_(int *icontxt, const char *order, int *nprow, int *npcol);
void blacs_gridinfo_(int *icontxt, int *nprow, int *npcol, int *myrow, int *mycol);
void blacs_gridexit_(int *icontxt);
void blacs_exit_(int *cont);

/* =========================================================================
 * Descriptor Utilities
 * ========================================================================= */

/** Initialize descriptor array */
void descinit_(int *desc, int *m, int *n, int *mb, int *nb,
               int *irsrc, int *icsrc, int *ictxt, int *lld, int *info);

/** Get local array size from descriptor */
int numroc_(int *n, int *nb, int *iproc, int *isrcproc, int *nprocs);

/* =========================================================================
 * PBLAS LEVEL 1 (52 operations: 13 × 4 precisions)
 * ========================================================================= */

/* SWAP */
void psswap_(int *n, float *x, int *ix, int *jx, int *descx, int *incx,
             float *y, int *iy, int *jy, int *descy, int *incy);
void pdswap_(int *n, double *x, int *ix, int *jx, int *descx, int *incx,
             double *y, int *iy, int *jy, int *descy, int *incy);
void pcswap_(int *n, float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *y, int *iy, int *jy, int *descy, int *incy);
void pzswap_(int *n, double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *y, int *iy, int *jy, int *descy, int *incy);

/* SCAL */
void psscal_(int *n, float *alpha, float *x, int *ix, int *jx, int *descx, int *incx);
void pdscal_(int *n, double *alpha, double *x, int *ix, int *jx, int *descx, int *incx);
void pcscal_(int *n, float _Complex *alpha, float _Complex *x, int *ix, int *jx, int *descx, int *incx);
void pzscal_(int *n, double _Complex *alpha, double _Complex *x, int *ix, int *jx, int *descx, int *incx);

/* COPY */
void pscopy_(int *n, const float *x, int *ix, int *jx, int *descx, int *incx,
             float *y, int *iy, int *jy, int *descy, int *incy);
void pdcopy_(int *n, const double *x, int *ix, int *jx, int *descx, int *incx,
             double *y, int *iy, int *jy, int *descy, int *incy);
void pccopy_(int *n, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *y, int *iy, int *jy, int *descy, int *incy);
void pzcopy_(int *n, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *y, int *iy, int *jy, int *descy, int *incy);

/* AXPY */
void psaxpy_(int *n, float *alpha, const float *x, int *ix, int *jx, int *descx, int *incx,
             float *y, int *iy, int *jy, int *descy, int *incy);
void pdaxpy_(int *n, double *alpha, const double *x, int *ix, int *jx, int *descx, int *incx,
             double *y, int *iy, int *jy, int *descy, int *incy);
void pcaxpy_(int *n, float _Complex *alpha, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *y, int *iy, int *jy, int *descy, int *incy);
void pzaxpy_(int *n, double _Complex *alpha, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *y, int *iy, int *jy, int *descy, int *incy);

/* DOT */
void psdot_(int *n, float *dot, const float *x, int *ix, int *jx, int *descx, int *incx,
            const float *y, int *iy, int *jy, int *descy, int *incy);
void pddot_(int *n, double *dot, const double *x, int *ix, int *jx, int *descx, int *incx,
            const double *y, int *iy, int *jy, int *descy, int *incy);
void pcdotu_(int *n, float _Complex *dot, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy);
void pzdotu_(int *n, double _Complex *dot, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const double _Complex *y, int *iy, int *jy, int *descy, int *incy);
void pcdotc_(int *n, float _Complex *dot, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy);
void pzdotc_(int *n, double _Complex *dot, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const double _Complex *y, int *iy, int *jy, int *descy, int *incy);

/* NRM2 */
void psnrm2_(int *n, float *norm, const float *x, int *ix, int *jx, int *descx, int *incx);
void pdnrm2_(int *n, double *norm, const double *x, int *ix, int *jx, int *descx, int *incx);
void pcnrm2_(int *n, float *norm, const float _Complex *x, int *ix, int *jx, int *descx, int *incx);
void pznrm2_(int *n, double *norm, const double _Complex *x, int *ix, int *jx, int *descx, int *incx);

/* ASUM */
void psasum_(int *n, float *asum, const float *x, int *ix, int *jx, int *descx, int *incx);
void pdasum_(int *n, double *asum, const double *x, int *ix, int *jx, int *descx, int *incx);
void pcasum_(int *n, float *asum, const float _Complex *x, int *ix, int *jx, int *descx, int *incx);
void pzasum_(int *n, double *asum, const double _Complex *x, int *ix, int *jx, int *descx, int *incx);

/* AMAX */
void psamax_(int *n, float *amax, int *indx, const float *x, int *ix, int *jx, int *descx, int *incx);
void pdamax_(int *n, double *amax, int *indx, const double *x, int *ix, int *jx, int *descx, int *incx);
void pcamax_(int *n, float *amax, int *indx, const float _Complex *x, int *ix, int *jx, int *descx, int *incx);
void pzamax_(int *n, double *amax, int *indx, const double _Complex *x, int *ix, int *jx, int *descx, int *incx);

/* =========================================================================
 * PBLAS LEVEL 2 (88 operations: 22 × 4 precisions)
 * ========================================================================= */

/* GEMV */
void psgemv_(const char *trans, int *m, int *n, float *alpha,
             const float *a, int *ia, int *ja, int *desca,
             const float *x, int *ix, int *jx, int *descx, int *incx,
             float *beta, float *y, int *iy, int *jy, int *descy, int *incy);
void pdgemv_(const char *trans, int *m, int *n, double *alpha,
             const double *a, int *ia, int *ja, int *desca,
             const double *x, int *ix, int *jx, int *descx, int *incx,
             double *beta, double *y, int *iy, int *jy, int *descy, int *incy);
void pcgemv_(const char *trans, int *m, int *n, float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *beta, float _Complex *y, int *iy, int *jy, int *descy, int *incy);
void pzgemv_(const char *trans, int *m, int *n, double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *beta, double _Complex *y, int *iy, int *jy, int *descy, int *incy);

/* SYMV / HEMV */
void pssymv_(const char *uplo, int *n, float *alpha,
             const float *a, int *ia, int *ja, int *desca,
             const float *x, int *ix, int *jx, int *descx, int *incx,
             float *beta, float *y, int *iy, int *jy, int *descy, int *incy);
void pdsymv_(const char *uplo, int *n, double *alpha,
             const double *a, int *ia, int *ja, int *desca,
             const double *x, int *ix, int *jx, int *descx, int *incx,
             double *beta, double *y, int *iy, int *jy, int *descy, int *incy);
void pchemv_(const char *uplo, int *n, float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *beta, float _Complex *y, int *iy, int *jy, int *descy, int *incy);
void pzhemv_(const char *uplo, int *n, double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *beta, double _Complex *y, int *iy, int *jy, int *descy, int *incy);

/* TRMV */
void pstrmv_(const char *uplo, const char *trans, const char *diag, int *n,
             const float *a, int *ia, int *ja, int *desca,
             float *x, int *ix, int *jx, int *descx, int *incx);
void pdtrmv_(const char *uplo, const char *trans, const char *diag, int *n,
             const double *a, int *ia, int *ja, int *desca,
             double *x, int *ix, int *jx, int *descx, int *incx);
void pctrmv_(const char *uplo, const char *trans, const char *diag, int *n,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *x, int *ix, int *jx, int *descx, int *incx);
void pztrmv_(const char *uplo, const char *trans, const char *diag, int *n,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *x, int *ix, int *jx, int *descx, int *incx);

/* TRSV */
void pstrsv_(const char *uplo, const char *trans, const char *diag, int *n,
             const float *a, int *ia, int *ja, int *desca,
             float *x, int *ix, int *jx, int *descx, int *incx);
void pdtrsv_(const char *uplo, const char *trans, const char *diag, int *n,
             const double *a, int *ia, int *ja, int *desca,
             double *x, int *ix, int *jx, int *descx, int *incx);
void pctrsv_(const char *uplo, const char *trans, const char *diag, int *n,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *x, int *ix, int *jx, int *descx, int *incx);
void pztrsv_(const char *uplo, const char *trans, const char *diag, int *n,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *x, int *ix, int *jx, int *descx, int *incx);

/* GER / GERU / GERC */
void psger_(int *m, int *n, float *alpha,
            const float *x, int *ix, int *jx, int *descx, int *incx,
            const float *y, int *iy, int *jy, int *descy, int *incy,
            float *a, int *ia, int *ja, int *desca);
void pdger_(int *m, int *n, double *alpha,
            const double *x, int *ix, int *jx, int *descx, int *incx,
            const double *y, int *iy, int *jy, int *descy, int *incy,
            double *a, int *ia, int *ja, int *desca);
void pcgeru_(int *m, int *n, float _Complex *alpha,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
             float _Complex *a, int *ia, int *ja, int *desca);
void pzgeru_(int *m, int *n, double _Complex *alpha,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
             double _Complex *a, int *ia, int *ja, int *desca);
void pcgerc_(int *m, int *n, float _Complex *alpha,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
             float _Complex *a, int *ia, int *ja, int *desca);
void pzgerc_(int *m, int *n, double _Complex *alpha,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
             double _Complex *a, int *ia, int *ja, int *desca);

/* SYR / HER */
void pssyr_(const char *uplo, int *n, float *alpha,
            const float *x, int *ix, int *jx, int *descx, int *incx,
            float *a, int *ia, int *ja, int *desca);
void pdsyr_(const char *uplo, int *n, double *alpha,
            const double *x, int *ix, int *jx, int *descx, int *incx,
            double *a, int *ia, int *ja, int *desca);
void pcher_(const char *uplo, int *n, float *alpha,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            float _Complex *a, int *ia, int *ja, int *desca);
void pzher_(const char *uplo, int *n, double *alpha,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            double _Complex *a, int *ia, int *ja, int *desca);

/* SYR2 / HER2 */
void pssyr2_(const char *uplo, int *n, float *alpha,
             const float *x, int *ix, int *jx, int *descx, int *incx,
             const float *y, int *iy, int *jy, int *descy, int *incy,
             float *a, int *ia, int *ja, int *desca);
void pdsyr2_(const char *uplo, int *n, double *alpha,
             const double *x, int *ix, int *jx, int *descx, int *incx,
             const double *y, int *iy, int *jy, int *descy, int *incy,
             double *a, int *ia, int *ja, int *desca);
void pcher2_(const char *uplo, int *n, float _Complex *alpha,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
             float _Complex *a, int *ia, int *ja, int *desca);
void pzher2_(const char *uplo, int *n, double _Complex *alpha,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
             double _Complex *a, int *ia, int *ja, int *desca);

/* =========================================================================
 * PBLAS LEVEL 3 (28 operations: 7 × 4 precisions)
 * ========================================================================= */

/* GEMM */
void psgemm_(const char *transa, const char *transb, int *m, int *n, int *k,
             float *alpha, const float *a, int *ia, int *ja, int *desca,
             const float *b, int *ib, int *jb, int *descb,
             float *beta, float *c, int *ic, int *jc, int *descc);
void pdgemm_(const char *transa, const char *transb, int *m, int *n, int *k,
             double *alpha, const double *a, int *ia, int *ja, int *desca,
             const double *b, int *ib, int *jb, int *descb,
             double *beta, double *c, int *ic, int *jc, int *descc);
void pcgemm_(const char *transa, const char *transb, int *m, int *n, int *k,
             float _Complex *alpha, const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *beta, float _Complex *c, int *ic, int *jc, int *descc);
void pzgemm_(const char *transa, const char *transb, int *m, int *n, int *k,
             double _Complex *alpha, const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *beta, double _Complex *c, int *ic, int *jc, int *descc);

/* SYMM / HEMM */
void pssymm_(const char *side, const char *uplo, int *m, int *n,
             float *alpha, const float *a, int *ia, int *ja, int *desca,
             const float *b, int *ib, int *jb, int *descb,
             float *beta, float *c, int *ic, int *jc, int *descc);
void pdsymm_(const char *side, const char *uplo, int *m, int *n,
             double *alpha, const double *a, int *ia, int *ja, int *desca,
             const double *b, int *ib, int *jb, int *descb,
             double *beta, double *c, int *ic, int *jc, int *descc);
void pchemm_(const char *side, const char *uplo, int *m, int *n,
             float _Complex *alpha, const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *beta, float _Complex *c, int *ic, int *jc, int *descc);
void pzhemm_(const char *side, const char *uplo, int *m, int *n,
             double _Complex *alpha, const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *beta, double _Complex *c, int *ic, int *jc, int *descc);

/* SYRK / HERK */
void pssyrk_(const char *uplo, const char *trans, int *n, int *k,
             float *alpha, const float *a, int *ia, int *ja, int *desca,
             float *beta, float *c, int *ic, int *jc, int *descc);
void pdsyrk_(const char *uplo, const char *trans, int *n, int *k,
             double *alpha, const double *a, int *ia, int *ja, int *desca,
             double *beta, double *c, int *ic, int *jc, int *descc);
void pcherk_(const char *uplo, const char *trans, int *n, int *k,
             float *alpha, const float _Complex *a, int *ia, int *ja, int *desca,
             float *beta, float _Complex *c, int *ic, int *jc, int *descc);
void pzherk_(const char *uplo, const char *trans, int *n, int *k,
             double *alpha, const double _Complex *a, int *ia, int *ja, int *desca,
             double *beta, double _Complex *c, int *ic, int *jc, int *descc);

/* SYR2K / HER2K */
void pssyr2k_(const char *uplo, const char *trans, int *n, int *k,
              float *alpha, const float *a, int *ia, int *ja, int *desca,
              const float *b, int *ib, int *jb, int *descb,
              float *beta, float *c, int *ic, int *jc, int *descc);
void pdsyr2k_(const char *uplo, const char *trans, int *n, int *k,
              double *alpha, const double *a, int *ia, int *ja, int *desca,
              const double *b, int *ib, int *jb, int *descb,
              double *beta, double *c, int *ic, int *jc, int *descc);
void pcher2k_(const char *uplo, const char *trans, int *n, int *k,
              float _Complex *alpha, const float _Complex *a, int *ia, int *ja, int *desca,
              const float _Complex *b, int *ib, int *jb, int *descb,
              float *beta, float _Complex *c, int *ic, int *jc, int *descc);
void pzher2k_(const char *uplo, const char *trans, int *n, int *k,
              double _Complex *alpha, const double _Complex *a, int *ia, int *ja, int *desca,
              const double _Complex *b, int *ib, int *jb, int *descb,
              double *beta, double _Complex *c, int *ic, int *jc, int *descc);

/* TRMM */
void pstrmm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, float *alpha,
             const float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb);
void pdtrmm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, double *alpha,
             const double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb);
void pctrmm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb);
void pztrmm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb);

/* TRSM */
void pstrsm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, float *alpha,
             const float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb);
void pdtrsm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, double *alpha,
             const double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb);
void pctrsm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb);
void pztrsm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb);

/* =========================================================================
 * ScaLAPACK DRIVERS (~124 operations: 31 × 4 precisions)
 * ========================================================================= */

/* Linear System Solvers - GESV */
void psgesv_(int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, int *ipiv,
             float *b, int *ib, int *jb, int *descb, int *info);
void pdgesv_(int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, int *ipiv,
             double *b, int *ib, int *jb, int *descb, int *info);
void pcgesv_(int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
             float _Complex *b, int *ib, int *jb, int *descb, int *info);
void pzgesv_(int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
             double _Complex *b, int *ib, int *jb, int *descb, int *info);

/* Positive Definite - POSV */
void psposv_(const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb, int *info);
void pdposv_(const char *uplo, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb, int *info);
void pcposv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb, int *info);
void pzposv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb, int *info);

/* Least Squares - GELS */
void psgels_(const char *trans, int *m, int *n, int *nrhs,
             float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb,
             float *work, int *lwork, int *info);
void pdgels_(const char *trans, int *m, int *n, int *nrhs,
             double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb,
             double *work, int *lwork, int *info);
void pcgels_(const char *trans, int *m, int *n, int *nrhs,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *work, int *lwork, int *info);
void pzgels_(const char *trans, int *m, int *n, int *nrhs,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *work, int *lwork, int *info);

/* Symmetric Eigenvalue - SYEV / HEEV */
void pssyev_(const char *jobz, const char *uplo, int *n,
             float *a, int *ia, int *ja, int *desca,
             float *w, float *z, int *iz, int *jz, int *descz,
             float *work, int *lwork, int *info);
void pdsyev_(const char *jobz, const char *uplo, int *n,
             double *a, int *ia, int *ja, int *desca,
             double *w, double *z, int *iz, int *jz, int *descz,
             double *work, int *lwork, int *info);
void pcheev_(const char *jobz, const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             float *w, float _Complex *z, int *iz, int *jz, int *descz,
             float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
void pzheev_(const char *jobz, const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             double *w, double _Complex *z, int *iz, int *jz, int *descz,
             double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);

/* Singular Value Decomposition - GESVD */
void psgesvd_(const char *jobu, const char *jobvt, int *m, int *n,
              float *a, int *ia, int *ja, int *desca,
              float *s, float *u, int *iu, int *ju, int *descu,
              float *vt, int *ivt, int *jvt, int *descvt,
              float *work, int *lwork, int *info);
void pdgesvd_(const char *jobu, const char *jobvt, int *m, int *n,
              double *a, int *ia, int *ja, int *desca,
              double *s, double *u, int *iu, int *ju, int *descu,
              double *vt, int *ivt, int *jvt, int *descvt,
              double *work, int *lwork, int *info);
void pcgesvd_(const char *jobu, const char *jobvt, int *m, int *n,
              float _Complex *a, int *ia, int *ja, int *desca,
              float *s, float _Complex *u, int *iu, int *ju, int *descu,
              float _Complex *vt, int *ivt, int *jvt, int *descvt,
              float _Complex *work, int *lwork, float *rwork, int *info);
void pzgesvd_(const char *jobu, const char *jobvt, int *m, int *n,
              double _Complex *a, int *ia, int *ja, int *desca,
              double *s, double _Complex *u, int *iu, int *ju, int *descu,
              double _Complex *vt, int *ivt, int *jvt, int *descvt,
              double _Complex *work, int *lwork, double *rwork, int *info);

/* =========================================================================
 * ScaLAPACK COMPUTATIONAL ROUTINES (~224 operations)
 * ========================================================================= */

/* LU Factorization - GETRF */
void psgetrf_(int *m, int *n, float *a, int *ia, int *ja, int *desca, int *ipiv, int *info);
void pdgetrf_(int *m, int *n, double *a, int *ia, int *ja, int *desca, int *ipiv, int *info);
void pcgetrf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, int *info);
void pzgetrf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, int *info);

/* Cholesky Factorization - POTRF */
void pspotrf_(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *info);
void pdpotrf_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *info);
void pcpotrf_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info);
void pzpotrf_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info);

/* QR Factorization - GEQRF */
void psgeqrf_(int *m, int *n, float *a, int *ia, int *ja, int *desca,
              float *tau, float *work, int *lwork, int *info);
void pdgeqrf_(int *m, int *n, double *a, int *ia, int *ja, int *desca,
              double *tau, double *work, int *lwork, int *info);
void pcgeqrf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *tau, float _Complex *work, int *lwork, int *info);
void pzgeqrf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *tau, double _Complex *work, int *lwork, int *info);

/* Solve using LU - GETRS */
void psgetrs_(const char *trans, int *n, int *nrhs,
              const float *a, int *ia, int *ja, int *desca, int *ipiv,
              float *b, int *ib, int *jb, int *descb, int *info);
void pdgetrs_(const char *trans, int *n, int *nrhs,
              const double *a, int *ia, int *ja, int *desca, int *ipiv,
              double *b, int *ib, int *jb, int *descb, int *info);
void pcgetrs_(const char *trans, int *n, int *nrhs,
              const float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
              float _Complex *b, int *ib, int *jb, int *descb, int *info);
void pzgetrs_(const char *trans, int *n, int *nrhs,
              const double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
              double _Complex *b, int *ib, int *jb, int *descb, int *info);

/* Solve using Cholesky - POTRS */
void pspotrs_(const char *uplo, int *n, int *nrhs,
              const float *a, int *ia, int *ja, int *desca,
              float *b, int *ib, int *jb, int *descb, int *info);
void pdpotrs_(const char *uplo, int *n, int *nrhs,
              const double *a, int *ia, int *ja, int *desca,
              double *b, int *ib, int *jb, int *descb, int *info);
void pcpotrs_(const char *uplo, int *n, int *nrhs,
              const float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *b, int *ib, int *jb, int *descb, int *info);
void pzpotrs_(const char *uplo, int *n, int *nrhs,
              const double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *b, int *ib, int *jb, int *descb, int *info);

/* Matrix Inversion - GETRI */
void psgetri_(int *n, float *a, int *ia, int *ja, int *desca, int *ipiv,
              float *work, int *lwork, int *iwork, int *liwork, int *info);
void pdgetri_(int *n, double *a, int *ia, int *ja, int *desca, int *ipiv,
              double *work, int *lwork, int *iwork, int *liwork, int *info);
void pcgetri_(int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
              float _Complex *work, int *lwork, int *iwork, int *liwork, int *info);
void pzgetri_(int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
              double _Complex *work, int *lwork, int *iwork, int *liwork, int *info);

/* Generate Q from QR - ORGQR / UNGQR */
void psorgqr_(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca,
              const float *tau, float *work, int *lwork, int *info);
void pdorgqr_(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca,
              const double *tau, double *work, int *lwork, int *info);
void pcungqr_(int *m, int *n, int *k, float _Complex *a, int *ia, int *ja, int *desca,
              const float _Complex *tau, float _Complex *work, int *lwork, int *info);
void pzungqr_(int *m, int *n, int *k, double _Complex *a, int *ia, int *ja, int *desca,
              const double _Complex *tau, double _Complex *work, int *lwork, int *info);

/* Reduction to Tridiagonal - SYTRD / HETRD */
void pssytrd_(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca,
              float *d, float *e, float *tau,
              float *work, int *lwork, int *info);
void pdsytrd_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca,
              double *d, double *e, double *tau,
              double *work, int *lwork, int *info);
void pchetrd_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca,
              float *d, float *e, float _Complex *tau,
              float _Complex *work, int *lwork, int *info);
void pzhetrd_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca,
              double *d, double *e, double _Complex *tau,
              double _Complex *work, int *lwork, int *info);

/* =========================================================================
 * ScaLAPACK AUXILIARY ROUTINES (~72 operations)
 * ========================================================================= */

/* Matrix Equilibration - GEEQU */
void psgeequ_(int *m, int *n, const float *a, int *ia, int *ja, int *desca,
              float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);
void pdgeequ_(int *m, int *n, const double *a, int *ia, int *ja, int *desca,
              double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);
void pcgeequ_(int *m, int *n, const float _Complex *a, int *ia, int *ja, int *desca,
              float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);
void pzgeequ_(int *m, int *n, const double _Complex *a, int *ia, int *ja, int *desca,
              double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);

/* Condition Number Estimation - GECON */
void psgecon_(const char *norm, int *n, const float *a, int *ia, int *ja, int *desca,
              float *anorm, float *rcond, float *work, int *lwork, int *iwork, int *liwork, int *info);
void pdgecon_(const char *norm, int *n, const double *a, int *ia, int *ja, int *desca,
              double *anorm, double *rcond, double *work, int *lwork, int *iwork, int *liwork, int *info);
void pcgecon_(const char *norm, int *n, const float _Complex *a, int *ia, int *ja, int *desca,
              float *anorm, float *rcond, float _Complex *work, int *lwork, float *rwork, int *info);
void pzgecon_(const char *norm, int *n, const double _Complex *a, int *ia, int *ja, int *desca,
              double *anorm, double *rcond, double _Complex *work, int *lwork, double *rwork, int *info);

/* Iterative Refinement - GERFS */
void psgerfs_(const char *trans, int *n, int *nrhs,
              const float *a, int *ia, int *ja, int *desca,
              const float *af, int *iaf, int *jaf, int *descaf, int *ipiv,
              const float *b, int *ib, int *jb, int *descb,
              float *x, int *ix, int *jx, int *descx,
              float *ferr, float *berr,
              float *work, int *lwork, int *iwork, int *liwork, int *info);
void pdgerfs_(const char *trans, int *n, int *nrhs,
              const double *a, int *ia, int *ja, int *desca,
              const double *af, int *iaf, int *jaf, int *descaf, int *ipiv,
              const double *b, int *ib, int *jb, int *descb,
              double *x, int *ix, int *jx, int *descx,
              double *ferr, double *berr,
              double *work, int *lwork, int *iwork, int *liwork, int *info);
void pcgerfs_(const char *trans, int *n, int *nrhs,
              const float _Complex *a, int *ia, int *ja, int *desca,
              const float _Complex *af, int *iaf, int *jaf, int *descaf, int *ipiv,
              const float _Complex *b, int *ib, int *jb, int *descb,
              float _Complex *x, int *ix, int *jx, int *descx,
              float *ferr, float *berr,
              float _Complex *work, int *lwork, float *rwork, int *iwork, int *liwork, int *info);
void pzgerfs_(const char *trans, int *n, int *nrhs,
              const double _Complex *a, int *ia, int *ja, int *desca,
              const double _Complex *af, int *iaf, int *jaf, int *descaf, int *ipiv,
              const double _Complex *b, int *ib, int *jb, int *descb,
              double _Complex *x, int *ix, int *jx, int *descx,
              double *ferr, double *berr,
              double _Complex *work, int *lwork, double *rwork, int *iwork, int *liwork, int *info);

/* =========================================================================
 * BATCH 7: PBLAS Complex Symmetric Level 2/3 + dot/ger
 * ========================================================================= */

/* Complex dot product (conjugate form) */
void pcdot_(int *n, float _Complex *dot,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const float _Complex *y, int *iy, int *jy, int *descy, int *incy);
void pcdot(int *n, float _Complex *dot,
           const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
           const float _Complex *y, int *iy, int *jy, int *descy, int *incy);
void pzdot_(int *n, double _Complex *dot,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const double _Complex *y, int *iy, int *jy, int *descy, int *incy);
void pzdot(int *n, double _Complex *dot,
           const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
           const double _Complex *y, int *iy, int *jy, int *descy, int *incy);

/* Complex rank-1 update (unconjugated) */
void pcger_(int *m, int *n, float _Complex *alpha,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
            float _Complex *a, int *ia, int *ja, int *desca);
void pcger(int *m, int *n, float _Complex *alpha,
           const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
           const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
           float _Complex *a, int *ia, int *ja, int *desca);
void pzger_(int *m, int *n, double _Complex *alpha,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
            double _Complex *a, int *ia, int *ja, int *desca);
void pzger(int *m, int *n, double _Complex *alpha,
           const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
           const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
           double _Complex *a, int *ia, int *ja, int *desca);

/* Complex symmetric matrix multiply */
void pcsymm_(const char *side, const char *uplo, int *m, int *n,
             float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *beta,
             float _Complex *c, int *ic, int *jc, int *descc);
void pcsymm(const char *side, const char *uplo, int *m, int *n,
            float _Complex *alpha,
            const float _Complex *a, int *ia, int *ja, int *desca,
            const float _Complex *b, int *ib, int *jb, int *descb,
            float _Complex *beta,
            float _Complex *c, int *ic, int *jc, int *descc);
void pzsymm_(const char *side, const char *uplo, int *m, int *n,
             double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *beta,
             double _Complex *c, int *ic, int *jc, int *descc);
void pzsymm(const char *side, const char *uplo, int *m, int *n,
            double _Complex *alpha,
            const double _Complex *a, int *ia, int *ja, int *desca,
            const double _Complex *b, int *ib, int *jb, int *descb,
            double _Complex *beta,
            double _Complex *c, int *ic, int *jc, int *descc);

/* Complex symmetric matrix-vector multiply */
void pcsymv_(const char *uplo, int *n, float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *beta,
             float _Complex *y, int *iy, int *jy, int *descy, int *incy);
void pcsymv(const char *uplo, int *n, float _Complex *alpha,
            const float _Complex *a, int *ia, int *ja, int *desca,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            float _Complex *beta,
            float _Complex *y, int *iy, int *jy, int *descy, int *incy);
void pzsymv_(const char *uplo, int *n, double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *beta,
             double _Complex *y, int *iy, int *jy, int *descy, int *incy);
void pzsymv(const char *uplo, int *n, double _Complex *alpha,
            const double _Complex *a, int *ia, int *ja, int *desca,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            double _Complex *beta,
            double _Complex *y, int *iy, int *jy, int *descy, int *incy);

/* Complex symmetric rank-1 update */
void pcsyr_(const char *uplo, int *n, float _Complex *alpha,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            float _Complex *a, int *ia, int *ja, int *desca);
void pcsyr(const char *uplo, int *n, float _Complex *alpha,
           const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
           float _Complex *a, int *ia, int *ja, int *desca);
void pzsyr_(const char *uplo, int *n, double _Complex *alpha,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            double _Complex *a, int *ia, int *ja, int *desca);
void pzsyr(const char *uplo, int *n, double _Complex *alpha,
           const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
           double _Complex *a, int *ia, int *ja, int *desca);

/* Complex symmetric rank-2 update */
void pcsyr2_(const char *uplo, int *n, float _Complex *alpha,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
             float _Complex *a, int *ia, int *ja, int *desca);
void pcsyr2(const char *uplo, int *n, float _Complex *alpha,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
            float _Complex *a, int *ia, int *ja, int *desca);
void pzsyr2_(const char *uplo, int *n, double _Complex *alpha,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
             double _Complex *a, int *ia, int *ja, int *desca);
void pzsyr2(const char *uplo, int *n, double _Complex *alpha,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
            double _Complex *a, int *ia, int *ja, int *desca);

/* Complex symmetric rank-k update */
void pcsyrk_(const char *uplo, const char *trans, int *n, int *k,
             float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *beta,
             float _Complex *c, int *ic, int *jc, int *descc);
void pcsyrk(const char *uplo, const char *trans, int *n, int *k,
            float _Complex *alpha,
            const float _Complex *a, int *ia, int *ja, int *desca,
            float _Complex *beta,
            float _Complex *c, int *ic, int *jc, int *descc);
void pzsyrk_(const char *uplo, const char *trans, int *n, int *k,
             double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *beta,
             double _Complex *c, int *ic, int *jc, int *descc);
void pzsyrk(const char *uplo, const char *trans, int *n, int *k,
            double _Complex *alpha,
            const double _Complex *a, int *ia, int *ja, int *desca,
            double _Complex *beta,
            double _Complex *c, int *ic, int *jc, int *descc);

/* Complex symmetric rank-2k update */
void pcsyr2k_(const char *uplo, const char *trans, int *n, int *k,
              float _Complex *alpha,
              const float _Complex *a, int *ia, int *ja, int *desca,
              const float _Complex *b, int *ib, int *jb, int *descb,
              float _Complex *beta,
              float _Complex *c, int *ic, int *jc, int *descc);
void pcsyr2k(const char *uplo, const char *trans, int *n, int *k,
             float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *beta,
             float _Complex *c, int *ic, int *jc, int *descc);
void pzsyr2k_(const char *uplo, const char *trans, int *n, int *k,
              double _Complex *alpha,
              const double _Complex *a, int *ia, int *ja, int *desca,
              const double _Complex *b, int *ib, int *jb, int *descb,
              double _Complex *beta,
              double _Complex *c, int *ic, int *jc, int *descc);
void pzsyr2k(const char *uplo, const char *trans, int *n, int *k,
             double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *beta,
             double _Complex *c, int *ic, int *jc, int *descc);

#ifdef __cplusplus
}
#endif

#endif /* SCALAPACK_REFERENCE_H */
