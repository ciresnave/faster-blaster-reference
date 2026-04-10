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

#include "fbr_export.h"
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
FBR_EXPORT void blacs_get_(int *icontxt, int *what, int *val);
FBR_EXPORT void blacs_gridinit_(int *icontxt, const char *order, int *nprow, int *npcol);
FBR_EXPORT void blacs_gridinfo_(int *icontxt, int *nprow, int *npcol, int *myrow, int *mycol);
FBR_EXPORT void blacs_gridexit_(int *icontxt);
FBR_EXPORT void blacs_exit_(int *cont);

/* =========================================================================
 * Descriptor Utilities
 * ========================================================================= */

/** Initialize descriptor array */
FBR_EXPORT void descinit_(int *desc, int *m, int *n, int *mb, int *nb,
               int *irsrc, int *icsrc, int *ictxt, int *lld, int *info);

/** Get local array size from descriptor */
FBR_EXPORT int numroc_(int *n, int *nb, int *iproc, int *isrcproc, int *nprocs);

/* =========================================================================
 * PBLAS LEVEL 1 (52 operations: 13 × 4 precisions)
 * ========================================================================= */

/* SWAP */
FBR_EXPORT void psswap_(int *n, float *x, int *ix, int *jx, int *descx, int *incx,
             float *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pdswap_(int *n, double *x, int *ix, int *jx, int *descx, int *incx,
             double *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pcswap_(int *n, float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pzswap_(int *n, double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *y, int *iy, int *jy, int *descy, int *incy);

/* SCAL */
FBR_EXPORT void psscal_(int *n, float *alpha, float *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pdscal_(int *n, double *alpha, double *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pcscal_(int *n, float _Complex *alpha, float _Complex *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pzscal_(int *n, double _Complex *alpha, double _Complex *x, int *ix, int *jx, int *descx, int *incx);

/* COPY */
FBR_EXPORT void pscopy_(int *n, const float *x, int *ix, int *jx, int *descx, int *incx,
             float *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pdcopy_(int *n, const double *x, int *ix, int *jx, int *descx, int *incx,
             double *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pccopy_(int *n, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pzcopy_(int *n, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *y, int *iy, int *jy, int *descy, int *incy);

/* AXPY */
FBR_EXPORT void psaxpy_(int *n, float *alpha, const float *x, int *ix, int *jx, int *descx, int *incx,
             float *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pdaxpy_(int *n, double *alpha, const double *x, int *ix, int *jx, int *descx, int *incx,
             double *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pcaxpy_(int *n, float _Complex *alpha, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pzaxpy_(int *n, double _Complex *alpha, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *y, int *iy, int *jy, int *descy, int *incy);

/* DOT */
FBR_EXPORT void psdot_(int *n, float *dot, const float *x, int *ix, int *jx, int *descx, int *incx,
            const float *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pddot_(int *n, double *dot, const double *x, int *ix, int *jx, int *descx, int *incx,
            const double *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pcdotu_(int *n, float _Complex *dot, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pzdotu_(int *n, double _Complex *dot, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const double _Complex *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pcdotc_(int *n, float _Complex *dot, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pzdotc_(int *n, double _Complex *dot, const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const double _Complex *y, int *iy, int *jy, int *descy, int *incy);

/* NRM2 */
FBR_EXPORT void psnrm2_(int *n, float *norm, const float *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pdnrm2_(int *n, double *norm, const double *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pcnrm2_(int *n, float *norm, const float _Complex *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pznrm2_(int *n, double *norm, const double _Complex *x, int *ix, int *jx, int *descx, int *incx);

/* ASUM */
FBR_EXPORT void psasum_(int *n, float *asum, const float *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pdasum_(int *n, double *asum, const double *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pcasum_(int *n, float *asum, const float _Complex *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pzasum_(int *n, double *asum, const double _Complex *x, int *ix, int *jx, int *descx, int *incx);

/* AMAX */
FBR_EXPORT void psamax_(int *n, float *amax, int *indx, const float *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pdamax_(int *n, double *amax, int *indx, const double *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pcamax_(int *n, float *amax, int *indx, const float _Complex *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pzamax_(int *n, double *amax, int *indx, const double _Complex *x, int *ix, int *jx, int *descx, int *incx);

/* =========================================================================
 * PBLAS LEVEL 2 (88 operations: 22 × 4 precisions)
 * ========================================================================= */

/* GEMV */
FBR_EXPORT void psgemv_(const char *trans, int *m, int *n, float *alpha,
             const float *a, int *ia, int *ja, int *desca,
             const float *x, int *ix, int *jx, int *descx, int *incx,
             float *beta, float *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pdgemv_(const char *trans, int *m, int *n, double *alpha,
             const double *a, int *ia, int *ja, int *desca,
             const double *x, int *ix, int *jx, int *descx, int *incx,
             double *beta, double *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pcgemv_(const char *trans, int *m, int *n, float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *beta, float _Complex *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pzgemv_(const char *trans, int *m, int *n, double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *beta, double _Complex *y, int *iy, int *jy, int *descy, int *incy);

/* SYMV / HEMV */
FBR_EXPORT void pssymv_(const char *uplo, int *n, float *alpha,
             const float *a, int *ia, int *ja, int *desca,
             const float *x, int *ix, int *jx, int *descx, int *incx,
             float *beta, float *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pdsymv_(const char *uplo, int *n, double *alpha,
             const double *a, int *ia, int *ja, int *desca,
             const double *x, int *ix, int *jx, int *descx, int *incx,
             double *beta, double *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pchemv_(const char *uplo, int *n, float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *beta, float _Complex *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pzhemv_(const char *uplo, int *n, double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *beta, double _Complex *y, int *iy, int *jy, int *descy, int *incy);

/* TRMV */
FBR_EXPORT void pstrmv_(const char *uplo, const char *trans, const char *diag, int *n,
             const float *a, int *ia, int *ja, int *desca,
             float *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pdtrmv_(const char *uplo, const char *trans, const char *diag, int *n,
             const double *a, int *ia, int *ja, int *desca,
             double *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pctrmv_(const char *uplo, const char *trans, const char *diag, int *n,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pztrmv_(const char *uplo, const char *trans, const char *diag, int *n,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *x, int *ix, int *jx, int *descx, int *incx);

/* TRSV */
FBR_EXPORT void pstrsv_(const char *uplo, const char *trans, const char *diag, int *n,
             const float *a, int *ia, int *ja, int *desca,
             float *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pdtrsv_(const char *uplo, const char *trans, const char *diag, int *n,
             const double *a, int *ia, int *ja, int *desca,
             double *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pctrsv_(const char *uplo, const char *trans, const char *diag, int *n,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pztrsv_(const char *uplo, const char *trans, const char *diag, int *n,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *x, int *ix, int *jx, int *descx, int *incx);

/* GER / GERU / GERC */
FBR_EXPORT void psger_(int *m, int *n, float *alpha,
            const float *x, int *ix, int *jx, int *descx, int *incx,
            const float *y, int *iy, int *jy, int *descy, int *incy,
            float *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pdger_(int *m, int *n, double *alpha,
            const double *x, int *ix, int *jx, int *descx, int *incx,
            const double *y, int *iy, int *jy, int *descy, int *incy,
            double *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pcgeru_(int *m, int *n, float _Complex *alpha,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
             float _Complex *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pzgeru_(int *m, int *n, double _Complex *alpha,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
             double _Complex *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pcgerc_(int *m, int *n, float _Complex *alpha,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
             float _Complex *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pzgerc_(int *m, int *n, double _Complex *alpha,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
             double _Complex *a, int *ia, int *ja, int *desca);

/* SYR / HER */
FBR_EXPORT void pssyr_(const char *uplo, int *n, float *alpha,
            const float *x, int *ix, int *jx, int *descx, int *incx,
            float *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pdsyr_(const char *uplo, int *n, double *alpha,
            const double *x, int *ix, int *jx, int *descx, int *incx,
            double *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pcher_(const char *uplo, int *n, float *alpha,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            float _Complex *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pzher_(const char *uplo, int *n, double *alpha,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            double _Complex *a, int *ia, int *ja, int *desca);

/* SYR2 / HER2 */
FBR_EXPORT void pssyr2_(const char *uplo, int *n, float *alpha,
             const float *x, int *ix, int *jx, int *descx, int *incx,
             const float *y, int *iy, int *jy, int *descy, int *incy,
             float *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pdsyr2_(const char *uplo, int *n, double *alpha,
             const double *x, int *ix, int *jx, int *descx, int *incx,
             const double *y, int *iy, int *jy, int *descy, int *incy,
             double *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pcher2_(const char *uplo, int *n, float _Complex *alpha,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
             float _Complex *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pzher2_(const char *uplo, int *n, double _Complex *alpha,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
             double _Complex *a, int *ia, int *ja, int *desca);

/* =========================================================================
 * PBLAS LEVEL 3 (28 operations: 7 × 4 precisions)
 * ========================================================================= */

/* GEMM */
FBR_EXPORT void psgemm_(const char *transa, const char *transb, int *m, int *n, int *k,
             float *alpha, const float *a, int *ia, int *ja, int *desca,
             const float *b, int *ib, int *jb, int *descb,
             float *beta, float *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pdgemm_(const char *transa, const char *transb, int *m, int *n, int *k,
             double *alpha, const double *a, int *ia, int *ja, int *desca,
             const double *b, int *ib, int *jb, int *descb,
             double *beta, double *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pcgemm_(const char *transa, const char *transb, int *m, int *n, int *k,
             float _Complex *alpha, const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *beta, float _Complex *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pzgemm_(const char *transa, const char *transb, int *m, int *n, int *k,
             double _Complex *alpha, const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *beta, double _Complex *c, int *ic, int *jc, int *descc);

/* SYMM / HEMM */
FBR_EXPORT void pssymm_(const char *side, const char *uplo, int *m, int *n,
             float *alpha, const float *a, int *ia, int *ja, int *desca,
             const float *b, int *ib, int *jb, int *descb,
             float *beta, float *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pdsymm_(const char *side, const char *uplo, int *m, int *n,
             double *alpha, const double *a, int *ia, int *ja, int *desca,
             const double *b, int *ib, int *jb, int *descb,
             double *beta, double *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pchemm_(const char *side, const char *uplo, int *m, int *n,
             float _Complex *alpha, const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *beta, float _Complex *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pzhemm_(const char *side, const char *uplo, int *m, int *n,
             double _Complex *alpha, const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *beta, double _Complex *c, int *ic, int *jc, int *descc);

/* SYRK / HERK */
FBR_EXPORT void pssyrk_(const char *uplo, const char *trans, int *n, int *k,
             float *alpha, const float *a, int *ia, int *ja, int *desca,
             float *beta, float *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pdsyrk_(const char *uplo, const char *trans, int *n, int *k,
             double *alpha, const double *a, int *ia, int *ja, int *desca,
             double *beta, double *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pcherk_(const char *uplo, const char *trans, int *n, int *k,
             float *alpha, const float _Complex *a, int *ia, int *ja, int *desca,
             float *beta, float _Complex *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pzherk_(const char *uplo, const char *trans, int *n, int *k,
             double *alpha, const double _Complex *a, int *ia, int *ja, int *desca,
             double *beta, double _Complex *c, int *ic, int *jc, int *descc);

/* SYR2K / HER2K */
FBR_EXPORT void pssyr2k_(const char *uplo, const char *trans, int *n, int *k,
              float *alpha, const float *a, int *ia, int *ja, int *desca,
              const float *b, int *ib, int *jb, int *descb,
              float *beta, float *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pdsyr2k_(const char *uplo, const char *trans, int *n, int *k,
              double *alpha, const double *a, int *ia, int *ja, int *desca,
              const double *b, int *ib, int *jb, int *descb,
              double *beta, double *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pcher2k_(const char *uplo, const char *trans, int *n, int *k,
              float _Complex *alpha, const float _Complex *a, int *ia, int *ja, int *desca,
              const float _Complex *b, int *ib, int *jb, int *descb,
              float *beta, float _Complex *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pzher2k_(const char *uplo, const char *trans, int *n, int *k,
              double _Complex *alpha, const double _Complex *a, int *ia, int *ja, int *desca,
              const double _Complex *b, int *ib, int *jb, int *descb,
              double *beta, double _Complex *c, int *ic, int *jc, int *descc);

/* TRMM */
FBR_EXPORT void pstrmm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, float *alpha,
             const float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb);
FBR_EXPORT void pdtrmm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, double *alpha,
             const double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb);
FBR_EXPORT void pctrmm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb);
FBR_EXPORT void pztrmm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb);

/* TRSM */
FBR_EXPORT void pstrsm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, float *alpha,
             const float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb);
FBR_EXPORT void pdtrsm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, double *alpha,
             const double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb);
FBR_EXPORT void pctrsm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb);
FBR_EXPORT void pztrsm_(const char *side, const char *uplo, const char *trans, const char *diag,
             int *m, int *n, double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb);

/* =========================================================================
 * ScaLAPACK DRIVERS (~124 operations: 31 × 4 precisions)
 * ========================================================================= */

/* Linear System Solvers - GESV */
FBR_EXPORT void psgesv_(int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, int *ipiv,
             float *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pdgesv_(int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, int *ipiv,
             double *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pcgesv_(int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
             float _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pzgesv_(int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
             double _Complex *b, int *ib, int *jb, int *descb, int *info);

/* Positive Definite - POSV */
FBR_EXPORT void psposv_(const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pdposv_(const char *uplo, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pcposv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pzposv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb, int *info);

/* Least Squares - GELS */
FBR_EXPORT void psgels_(const char *trans, int *m, int *n, int *nrhs,
             float *a, int *ia, int *ja, int *desca,
             float *b, int *ib, int *jb, int *descb,
             float *work, int *lwork, int *info);
FBR_EXPORT void pdgels_(const char *trans, int *m, int *n, int *nrhs,
             double *a, int *ia, int *ja, int *desca,
             double *b, int *ib, int *jb, int *descb,
             double *work, int *lwork, int *info);
FBR_EXPORT void pcgels_(const char *trans, int *m, int *n, int *nrhs,
             float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzgels_(const char *trans, int *m, int *n, int *nrhs,
             double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *work, int *lwork, int *info);

/* Symmetric Eigenvalue - SYEV / HEEV */
FBR_EXPORT void pssyev_(const char *jobz, const char *uplo, int *n,
             float *a, int *ia, int *ja, int *desca,
             float *w, float *z, int *iz, int *jz, int *descz,
             float *work, int *lwork, int *info);
FBR_EXPORT void pdsyev_(const char *jobz, const char *uplo, int *n,
             double *a, int *ia, int *ja, int *desca,
             double *w, double *z, int *iz, int *jz, int *descz,
             double *work, int *lwork, int *info);
FBR_EXPORT void pcheev_(const char *jobz, const char *uplo, int *n,
             float _Complex *a, int *ia, int *ja, int *desca,
             float *w, float _Complex *z, int *iz, int *jz, int *descz,
             float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
FBR_EXPORT void pzheev_(const char *jobz, const char *uplo, int *n,
             double _Complex *a, int *ia, int *ja, int *desca,
             double *w, double _Complex *z, int *iz, int *jz, int *descz,
             double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);

/* Singular Value Decomposition - GESVD */
FBR_EXPORT void psgesvd_(const char *jobu, const char *jobvt, int *m, int *n,
              float *a, int *ia, int *ja, int *desca,
              float *s, float *u, int *iu, int *ju, int *descu,
              float *vt, int *ivt, int *jvt, int *descvt,
              float *work, int *lwork, int *info);
FBR_EXPORT void pdgesvd_(const char *jobu, const char *jobvt, int *m, int *n,
              double *a, int *ia, int *ja, int *desca,
              double *s, double *u, int *iu, int *ju, int *descu,
              double *vt, int *ivt, int *jvt, int *descvt,
              double *work, int *lwork, int *info);
FBR_EXPORT void pcgesvd_(const char *jobu, const char *jobvt, int *m, int *n,
              float _Complex *a, int *ia, int *ja, int *desca,
              float *s, float _Complex *u, int *iu, int *ju, int *descu,
              float _Complex *vt, int *ivt, int *jvt, int *descvt,
              float _Complex *work, int *lwork, float *rwork, int *info);
FBR_EXPORT void pzgesvd_(const char *jobu, const char *jobvt, int *m, int *n,
              double _Complex *a, int *ia, int *ja, int *desca,
              double *s, double _Complex *u, int *iu, int *ju, int *descu,
              double _Complex *vt, int *ivt, int *jvt, int *descvt,
              double _Complex *work, int *lwork, double *rwork, int *info);

/* =========================================================================
 * ScaLAPACK COMPUTATIONAL ROUTINES (~224 operations)
 * ========================================================================= */

/* LU Factorization - GETRF */
FBR_EXPORT void psgetrf_(int *m, int *n, float *a, int *ia, int *ja, int *desca, int *ipiv, int *info);
FBR_EXPORT void pdgetrf_(int *m, int *n, double *a, int *ia, int *ja, int *desca, int *ipiv, int *info);
FBR_EXPORT void pcgetrf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, int *info);
FBR_EXPORT void pzgetrf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, int *info);

/* Cholesky Factorization - POTRF */
FBR_EXPORT void pspotrf_(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *info);
FBR_EXPORT void pdpotrf_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *info);
FBR_EXPORT void pcpotrf_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info);
FBR_EXPORT void pzpotrf_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info);

/* QR Factorization - GEQRF */
FBR_EXPORT void psgeqrf_(int *m, int *n, float *a, int *ia, int *ja, int *desca,
              float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void pdgeqrf_(int *m, int *n, double *a, int *ia, int *ja, int *desca,
              double *tau, double *work, int *lwork, int *info);
FBR_EXPORT void pcgeqrf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *tau, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzgeqrf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *tau, double _Complex *work, int *lwork, int *info);

/* Solve using LU - GETRS */
FBR_EXPORT void psgetrs_(const char *trans, int *n, int *nrhs,
              const float *a, int *ia, int *ja, int *desca, int *ipiv,
              float *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pdgetrs_(const char *trans, int *n, int *nrhs,
              const double *a, int *ia, int *ja, int *desca, int *ipiv,
              double *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pcgetrs_(const char *trans, int *n, int *nrhs,
              const float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
              float _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pzgetrs_(const char *trans, int *n, int *nrhs,
              const double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
              double _Complex *b, int *ib, int *jb, int *descb, int *info);

/* Solve using Cholesky - POTRS */
FBR_EXPORT void pspotrs_(const char *uplo, int *n, int *nrhs,
              const float *a, int *ia, int *ja, int *desca,
              float *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pdpotrs_(const char *uplo, int *n, int *nrhs,
              const double *a, int *ia, int *ja, int *desca,
              double *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pcpotrs_(const char *uplo, int *n, int *nrhs,
              const float _Complex *a, int *ia, int *ja, int *desca,
              float _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pzpotrs_(const char *uplo, int *n, int *nrhs,
              const double _Complex *a, int *ia, int *ja, int *desca,
              double _Complex *b, int *ib, int *jb, int *descb, int *info);

/* Matrix Inversion - GETRI */
FBR_EXPORT void psgetri_(int *n, float *a, int *ia, int *ja, int *desca, int *ipiv,
              float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pdgetri_(int *n, double *a, int *ia, int *ja, int *desca, int *ipiv,
              double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pcgetri_(int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
              float _Complex *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pzgetri_(int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
              double _Complex *work, int *lwork, int *iwork, int *liwork, int *info);

/* Generate Q from QR - ORGQR / UNGQR */
FBR_EXPORT void psorgqr_(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca,
              const float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void pdorgqr_(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca,
              const double *tau, double *work, int *lwork, int *info);
FBR_EXPORT void pcungqr_(int *m, int *n, int *k, float _Complex *a, int *ia, int *ja, int *desca,
              const float _Complex *tau, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzungqr_(int *m, int *n, int *k, double _Complex *a, int *ia, int *ja, int *desca,
              const double _Complex *tau, double _Complex *work, int *lwork, int *info);

/* Reduction to Tridiagonal - SYTRD / HETRD */
FBR_EXPORT void pssytrd_(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca,
              float *d, float *e, float *tau,
              float *work, int *lwork, int *info);
FBR_EXPORT void pdsytrd_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca,
              double *d, double *e, double *tau,
              double *work, int *lwork, int *info);
FBR_EXPORT void pchetrd_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca,
              float *d, float *e, float _Complex *tau,
              float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzhetrd_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca,
              double *d, double *e, double _Complex *tau,
              double _Complex *work, int *lwork, int *info);

/* =========================================================================
 * ScaLAPACK AUXILIARY ROUTINES (~72 operations)
 * ========================================================================= */

/* Matrix Equilibration - GEEQU */
FBR_EXPORT void psgeequ_(int *m, int *n, const float *a, int *ia, int *ja, int *desca,
              float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);
FBR_EXPORT void pdgeequ_(int *m, int *n, const double *a, int *ia, int *ja, int *desca,
              double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);
FBR_EXPORT void pcgeequ_(int *m, int *n, const float _Complex *a, int *ia, int *ja, int *desca,
              float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);
FBR_EXPORT void pzgeequ_(int *m, int *n, const double _Complex *a, int *ia, int *ja, int *desca,
              double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);

/* Condition Number Estimation - GECON */
FBR_EXPORT void psgecon_(const char *norm, int *n, const float *a, int *ia, int *ja, int *desca,
              float *anorm, float *rcond, float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pdgecon_(const char *norm, int *n, const double *a, int *ia, int *ja, int *desca,
              double *anorm, double *rcond, double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pcgecon_(const char *norm, int *n, const float _Complex *a, int *ia, int *ja, int *desca,
              float *anorm, float *rcond, float _Complex *work, int *lwork, float *rwork, int *info);
FBR_EXPORT void pzgecon_(const char *norm, int *n, const double _Complex *a, int *ia, int *ja, int *desca,
              double *anorm, double *rcond, double _Complex *work, int *lwork, double *rwork, int *info);

/* Iterative Refinement - GERFS */
FBR_EXPORT void psgerfs_(const char *trans, int *n, int *nrhs,
              const float *a, int *ia, int *ja, int *desca,
              const float *af, int *iaf, int *jaf, int *descaf, int *ipiv,
              const float *b, int *ib, int *jb, int *descb,
              float *x, int *ix, int *jx, int *descx,
              float *ferr, float *berr,
              float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pdgerfs_(const char *trans, int *n, int *nrhs,
              const double *a, int *ia, int *ja, int *desca,
              const double *af, int *iaf, int *jaf, int *descaf, int *ipiv,
              const double *b, int *ib, int *jb, int *descb,
              double *x, int *ix, int *jx, int *descx,
              double *ferr, double *berr,
              double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pcgerfs_(const char *trans, int *n, int *nrhs,
              const float _Complex *a, int *ia, int *ja, int *desca,
              const float _Complex *af, int *iaf, int *jaf, int *descaf, int *ipiv,
              const float _Complex *b, int *ib, int *jb, int *descb,
              float _Complex *x, int *ix, int *jx, int *descx,
              float *ferr, float *berr,
              float _Complex *work, int *lwork, float *rwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pzgerfs_(const char *trans, int *n, int *nrhs,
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
FBR_EXPORT void pcdot_(int *n, float _Complex *dot,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const float _Complex *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pcdot(int *n, float _Complex *dot,
           const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
           const float _Complex *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pzdot_(int *n, double _Complex *dot,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const double _Complex *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pzdot(int *n, double _Complex *dot,
           const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
           const double _Complex *y, int *iy, int *jy, int *descy, int *incy);

/* Complex rank-1 update (unconjugated) */
FBR_EXPORT void pcger_(int *m, int *n, float _Complex *alpha,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
            float _Complex *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pcger(int *m, int *n, float _Complex *alpha,
           const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
           const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
           float _Complex *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pzger_(int *m, int *n, double _Complex *alpha,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
            double _Complex *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pzger(int *m, int *n, double _Complex *alpha,
           const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
           const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
           double _Complex *a, int *ia, int *ja, int *desca);

/* Complex symmetric matrix multiply */
FBR_EXPORT void pcsymm_(const char *side, const char *uplo, int *m, int *n,
             float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *beta,
             float _Complex *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pcsymm(const char *side, const char *uplo, int *m, int *n,
            float _Complex *alpha,
            const float _Complex *a, int *ia, int *ja, int *desca,
            const float _Complex *b, int *ib, int *jb, int *descb,
            float _Complex *beta,
            float _Complex *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pzsymm_(const char *side, const char *uplo, int *m, int *n,
             double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *beta,
             double _Complex *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pzsymm(const char *side, const char *uplo, int *m, int *n,
            double _Complex *alpha,
            const double _Complex *a, int *ia, int *ja, int *desca,
            const double _Complex *b, int *ib, int *jb, int *descb,
            double _Complex *beta,
            double _Complex *c, int *ic, int *jc, int *descc);

/* Complex symmetric matrix-vector multiply */
FBR_EXPORT void pcsymv_(const char *uplo, int *n, float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             float _Complex *beta,
             float _Complex *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pcsymv(const char *uplo, int *n, float _Complex *alpha,
            const float _Complex *a, int *ia, int *ja, int *desca,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            float _Complex *beta,
            float _Complex *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pzsymv_(const char *uplo, int *n, double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             double _Complex *beta,
             double _Complex *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pzsymv(const char *uplo, int *n, double _Complex *alpha,
            const double _Complex *a, int *ia, int *ja, int *desca,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            double _Complex *beta,
            double _Complex *y, int *iy, int *jy, int *descy, int *incy);

/* Complex symmetric rank-1 update */
FBR_EXPORT void pcsyr_(const char *uplo, int *n, float _Complex *alpha,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            float _Complex *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pcsyr(const char *uplo, int *n, float _Complex *alpha,
           const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
           float _Complex *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pzsyr_(const char *uplo, int *n, double _Complex *alpha,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            double _Complex *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pzsyr(const char *uplo, int *n, double _Complex *alpha,
           const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
           double _Complex *a, int *ia, int *ja, int *desca);

/* Complex symmetric rank-2 update */
FBR_EXPORT void pcsyr2_(const char *uplo, int *n, float _Complex *alpha,
             const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
             float _Complex *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pcsyr2(const char *uplo, int *n, float _Complex *alpha,
            const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
            float _Complex *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pzsyr2_(const char *uplo, int *n, double _Complex *alpha,
             const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
             const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
             double _Complex *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pzsyr2(const char *uplo, int *n, double _Complex *alpha,
            const double _Complex *x, int *ix, int *jx, int *descx, int *incx,
            const double _Complex *y, int *iy, int *jy, int *descy, int *incy,
            double _Complex *a, int *ia, int *ja, int *desca);

/* Complex symmetric rank-k update */
FBR_EXPORT void pcsyrk_(const char *uplo, const char *trans, int *n, int *k,
             float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             float _Complex *beta,
             float _Complex *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pcsyrk(const char *uplo, const char *trans, int *n, int *k,
            float _Complex *alpha,
            const float _Complex *a, int *ia, int *ja, int *desca,
            float _Complex *beta,
            float _Complex *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pzsyrk_(const char *uplo, const char *trans, int *n, int *k,
             double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             double _Complex *beta,
             double _Complex *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pzsyrk(const char *uplo, const char *trans, int *n, int *k,
            double _Complex *alpha,
            const double _Complex *a, int *ia, int *ja, int *desca,
            double _Complex *beta,
            double _Complex *c, int *ic, int *jc, int *descc);

/* Complex symmetric rank-2k update */
FBR_EXPORT void pcsyr2k_(const char *uplo, const char *trans, int *n, int *k,
              float _Complex *alpha,
              const float _Complex *a, int *ia, int *ja, int *desca,
              const float _Complex *b, int *ib, int *jb, int *descb,
              float _Complex *beta,
              float _Complex *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pcsyr2k(const char *uplo, const char *trans, int *n, int *k,
             float _Complex *alpha,
             const float _Complex *a, int *ia, int *ja, int *desca,
             const float _Complex *b, int *ib, int *jb, int *descb,
             float _Complex *beta,
             float _Complex *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pzsyr2k_(const char *uplo, const char *trans, int *n, int *k,
              double _Complex *alpha,
              const double _Complex *a, int *ia, int *ja, int *desca,
              const double _Complex *b, int *ib, int *jb, int *descb,
              double _Complex *beta,
              double _Complex *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pzsyr2k(const char *uplo, const char *trans, int *n, int *k,
             double _Complex *alpha,
             const double _Complex *a, int *ia, int *ja, int *desca,
             const double _Complex *b, int *ib, int *jb, int *descb,
             double _Complex *beta,
             double _Complex *c, int *ic, int *jc, int *descc);

#ifdef __cplusplus
}
#endif


/* Batch 8: GE driver routines */
FBR_EXPORT void psgebrd_(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *d, float *e, float *tauq, float *taup, float *work, int *lwork, int *info);
FBR_EXPORT void psgebrd(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *d, float *e, float *tauq, float *taup, float *work, int *lwork, int *info);
FBR_EXPORT void pdgebrd_(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *d, double *e, double *tauq, double *taup, double *work, int *lwork, int *info);
FBR_EXPORT void pdgebrd(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *d, double *e, double *tauq, double *taup, double *work, int *lwork, int *info);
FBR_EXPORT void pcgebrd_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *d, float *e, float _Complex *tauq, float _Complex *taup, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pcgebrd(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *d, float *e, float _Complex *tauq, float _Complex *taup, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzgebrd_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *d, double *e, double _Complex *tauq, double _Complex *taup, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzgebrd(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *d, double *e, double _Complex *tauq, double _Complex *taup, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void psgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, float *a, int *ia, int *ja, int *desca, float *wr, float *wi, float *vl, int *ldvl, float *vr, int *ldvr, int *ilo, int *ihi, float *scale, float *abnrm, float *rconde, float *rcondv, float *work, int *lwork, int *iwork, int *info);
FBR_EXPORT void psgeevx(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, float *a, int *ia, int *ja, int *desca, float *wr, float *wi, float *vl, int *ldvl, float *vr, int *ldvr, int *ilo, int *ihi, float *scale, float *abnrm, float *rconde, float *rcondv, float *work, int *lwork, int *iwork, int *info);
FBR_EXPORT void pdgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, double *a, int *ia, int *ja, int *desca, double *wr, double *wi, double *vl, int *ldvl, double *vr, int *ldvr, int *ilo, int *ihi, double *scale, double *abnrm, double *rconde, double *rcondv, double *work, int *lwork, int *iwork, int *info);
FBR_EXPORT void pdgeevx(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, double *a, int *ia, int *ja, int *desca, double *wr, double *wi, double *vl, int *ldvl, double *vr, int *ldvr, int *ilo, int *ihi, double *scale, double *abnrm, double *rconde, double *rcondv, double *work, int *lwork, int *iwork, int *info);
FBR_EXPORT void pcgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *w, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr, int *ilo, int *ihi, float *scale, float *abnrm, float *rconde, float *rcondv, float _Complex *work, int *lwork, float *rwork, int *info);
FBR_EXPORT void pcgeevx(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *w, float _Complex *vl, int *ldvl, float _Complex *vr, int *ldvr, int *ilo, int *ihi, float *scale, float *abnrm, float *rconde, float *rcondv, float _Complex *work, int *lwork, float *rwork, int *info);
FBR_EXPORT void pzgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *w, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr, int *ilo, int *ihi, double *scale, double *abnrm, double *rconde, double *rcondv, double _Complex *work, int *lwork, double *rwork, int *info);
FBR_EXPORT void pzgeevx(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *w, double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr, int *ilo, int *ihi, double *scale, double *abnrm, double *rconde, double *rcondv, double _Complex *work, int *lwork, double *rwork, int *info);
FBR_EXPORT void psgehrd_(int *n, int *ilo, int *ihi, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void psgehrd(int *n, int *ilo, int *ihi, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void pdgehrd_(int *n, int *ilo, int *ihi, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork, int *info);
FBR_EXPORT void pdgehrd(int *n, int *ilo, int *ihi, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork, int *info);
FBR_EXPORT void pcgehrd_(int *n, int *ilo, int *ihi, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pcgehrd(int *n, int *ilo, int *ihi, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzgehrd_(int *n, int *ilo, int *ihi, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzgehrd(int *n, int *ilo, int *ihi, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void psgelqf_(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void psgelqf(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void pdgelqf_(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork, int *info);
FBR_EXPORT void pdgelqf(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork, int *info);
FBR_EXPORT void pcgelqf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pcgelqf(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzgelqf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzgelqf(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void psgelss_(int *m, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, float *s, float *rcond, int *rank, float *work, int *lwork, int *info);
FBR_EXPORT void psgelss(int *m, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, float *s, float *rcond, int *rank, float *work, int *lwork, int *info);
FBR_EXPORT void pdgelss_(int *m, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, double *s, double *rcond, int *rank, double *work, int *lwork, int *info);
FBR_EXPORT void pdgelss(int *m, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, double *s, double *rcond, int *rank, double *work, int *lwork, int *info);
FBR_EXPORT void pcgelss_(int *m, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *s, float *rcond, int *rank, float _Complex *work, int *lwork, float *rwork, int *info);
FBR_EXPORT void pcgelss(int *m, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *s, float *rcond, int *rank, float _Complex *work, int *lwork, float *rwork, int *info);
FBR_EXPORT void pzgelss_(int *m, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *s, double *rcond, int *rank, double _Complex *work, int *lwork, double *rwork, int *info);
FBR_EXPORT void pzgelss(int *m, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *s, double *rcond, int *rank, double _Complex *work, int *lwork, double *rwork, int *info);
FBR_EXPORT void psgelsy_(int *m, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, int *jpvt, float *rcond, int *rank, float *work, int *lwork, int *info);
FBR_EXPORT void psgelsy(int *m, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, int *jpvt, float *rcond, int *rank, float *work, int *lwork, int *info);
FBR_EXPORT void pdgelsy_(int *m, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, int *jpvt, double *rcond, int *rank, double *work, int *lwork, int *info);
FBR_EXPORT void pdgelsy(int *m, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, int *jpvt, double *rcond, int *rank, double *work, int *lwork, int *info);
FBR_EXPORT void pcgelsy_(int *m, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, int *jpvt, float *rcond, int *rank, float _Complex *work, int *lwork, float *rwork, int *info);
FBR_EXPORT void pcgelsy(int *m, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, int *jpvt, float *rcond, int *rank, float _Complex *work, int *lwork, float *rwork, int *info);
FBR_EXPORT void pzgelsy_(int *m, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, int *jpvt, double *rcond, int *rank, double _Complex *work, int *lwork, double *rwork, int *info);
FBR_EXPORT void pzgelsy(int *m, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, int *jpvt, double *rcond, int *rank, double _Complex *work, int *lwork, double *rwork, int *info);
FBR_EXPORT void psgeqlf_(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void psgeqlf(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void pdgeqlf_(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork, int *info);
FBR_EXPORT void pdgeqlf(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork, int *info);
FBR_EXPORT void pcgeqlf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pcgeqlf(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzgeqlf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzgeqlf(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void psgerqf_(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void psgerqf(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void pdgerqf_(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork, int *info);
FBR_EXPORT void pdgerqf(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork, int *info);
FBR_EXPORT void pcgerqf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pcgerqf(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzgerqf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzgerqf(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void psgesdd_(const char *jobz, int *m, int *n, float *a, int *ia, int *ja, int *desca, float *s, float *u, int *iu, int *ju, int *descu, float *vt, int *ivt, int *jvt, int *descvt, float *work, int *lwork, int *iwork, int *info);
FBR_EXPORT void psgesdd(const char *jobz, int *m, int *n, float *a, int *ia, int *ja, int *desca, float *s, float *u, int *iu, int *ju, int *descu, float *vt, int *ivt, int *jvt, int *descvt, float *work, int *lwork, int *iwork, int *info);
FBR_EXPORT void pdgesdd_(const char *jobz, int *m, int *n, double *a, int *ia, int *ja, int *desca, double *s, double *u, int *iu, int *ju, int *descu, double *vt, int *ivt, int *jvt, int *descvt, double *work, int *lwork, int *iwork, int *info);
FBR_EXPORT void pdgesdd(const char *jobz, int *m, int *n, double *a, int *ia, int *ja, int *desca, double *s, double *u, int *iu, int *ju, int *descu, double *vt, int *ivt, int *jvt, int *descvt, double *work, int *lwork, int *iwork, int *info);
FBR_EXPORT void pcgesdd_(const char *jobz, int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *s, float _Complex *u, int *iu, int *ju, int *descu, float _Complex *vt, int *ivt, int *jvt, int *descvt, float _Complex *work, int *lwork, float *rwork, int *iwork, int *info);
FBR_EXPORT void pcgesdd(const char *jobz, int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *s, float _Complex *u, int *iu, int *ju, int *descu, float _Complex *vt, int *ivt, int *jvt, int *descvt, float _Complex *work, int *lwork, float *rwork, int *iwork, int *info);
FBR_EXPORT void pzgesdd_(const char *jobz, int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *s, double _Complex *u, int *iu, int *ju, int *descu, double _Complex *vt, int *ivt, int *jvt, int *descvt, double _Complex *work, int *lwork, double *rwork, int *iwork, int *info);
FBR_EXPORT void pzgesdd(const char *jobz, int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *s, double _Complex *u, int *iu, int *ju, int *descu, double _Complex *vt, int *ivt, int *jvt, int *descvt, double _Complex *work, int *lwork, double *rwork, int *iwork, int *info);
FBR_EXPORT void psgesvx_(const char *fact, const char *trans, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, float *af, int *iaf, int *jaf, int *descaf, int *ipiv, char *equed, float *r, float *c, float *b, int *ib, int *jb, int *descb, float *x, int *ix, int *jx, int *descx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);
FBR_EXPORT void psgesvx(const char *fact, const char *trans, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, float *af, int *iaf, int *jaf, int *descaf, int *ipiv, char *equed, float *r, float *c, float *b, int *ib, int *jb, int *descb, float *x, int *ix, int *jx, int *descx, float *rcond, float *ferr, float *berr, float *work, int *iwork, int *info);
FBR_EXPORT void pdgesvx_(const char *fact, const char *trans, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, double *af, int *iaf, int *jaf, int *descaf, int *ipiv, char *equed, double *r, double *c, double *b, int *ib, int *jb, int *descb, double *x, int *ix, int *jx, int *descx, double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info);
FBR_EXPORT void pdgesvx(const char *fact, const char *trans, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, double *af, int *iaf, int *jaf, int *descaf, int *ipiv, char *equed, double *r, double *c, double *b, int *ib, int *jb, int *descb, double *x, int *ix, int *jx, int *descx, double *rcond, double *ferr, double *berr, double *work, int *iwork, int *info);
FBR_EXPORT void pcgesvx_(const char *fact, const char *trans, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *af, int *iaf, int *jaf, int *descaf, int *ipiv, char *equed, float *r, float *c, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *x, int *ix, int *jx, int *descx, float *rcond, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
FBR_EXPORT void pcgesvx(const char *fact, const char *trans, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *af, int *iaf, int *jaf, int *descaf, int *ipiv, char *equed, float *r, float *c, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *x, int *ix, int *jx, int *descx, float *rcond, float *ferr, float *berr, float _Complex *work, float *rwork, int *info);
FBR_EXPORT void pzgesvx_(const char *fact, const char *trans, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *af, int *iaf, int *jaf, int *descaf, int *ipiv, char *equed, double *r, double *c, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *x, int *ix, int *jx, int *descx, double *rcond, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
FBR_EXPORT void pzgesvx(const char *fact, const char *trans, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *af, int *iaf, int *jaf, int *descaf, int *ipiv, char *equed, double *r, double *c, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *x, int *ix, int *jx, int *descx, double *rcond, double *ferr, double *berr, double _Complex *work, double *rwork, int *info);
FBR_EXPORT void psgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, float *q, int *iq, int *jq, int *descq, float *z, int *iz, int *jz, int *descz, int *info);
FBR_EXPORT void psgghrd(const char *compq, const char *compz, int *n, int *ilo, int *ihi, float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, float *q, int *iq, int *jq, int *descq, float *z, int *iz, int *jz, int *descz, int *info);
FBR_EXPORT void pdgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, double *q, int *iq, int *jq, int *descq, double *z, int *iz, int *jz, int *descz, int *info);
FBR_EXPORT void pdgghrd(const char *compq, const char *compz, int *n, int *ilo, int *ihi, double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, double *q, int *iq, int *jq, int *descq, double *z, int *iz, int *jz, int *descz, int *info);
FBR_EXPORT void pcgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *q, int *iq, int *jq, int *descq, float _Complex *z, int *iz, int *jz, int *descz, int *info);
FBR_EXPORT void pcgghrd(const char *compq, const char *compz, int *n, int *ilo, int *ihi, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *q, int *iq, int *jq, int *descq, float _Complex *z, int *iz, int *jz, int *descz, int *info);
FBR_EXPORT void pzgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *q, int *iq, int *jq, int *descq, double _Complex *z, int *iz, int *jz, int *descz, int *info);
FBR_EXPORT void pzgghrd(const char *compq, const char *compz, int *n, int *ilo, int *ihi, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *q, int *iq, int *jq, int *descq, double _Complex *z, int *iz, int *jz, int *descz, int *info);


/* Batch 9: Band, OrmQr/UnmQr, Triangular routines */
FBR_EXPORT void psgbsv_(int *n, int *kl, int *ku, int *nrhs, float *ab, int *iab, int *jab, int *descab, int *ipiv, float *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void psgbsv(int *n, int *kl, int *ku, int *nrhs, float *ab, int *iab, int *jab, int *descab, int *ipiv, float *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pdgbsv_(int *n, int *kl, int *ku, int *nrhs, double *ab, int *iab, int *jab, int *descab, int *ipiv, double *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pdgbsv(int *n, int *kl, int *ku, int *nrhs, double *ab, int *iab, int *jab, int *descab, int *ipiv, double *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pcgbsv_(int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pcgbsv(int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pzgbsv_(int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pzgbsv(int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void psgbtrf_(int *n, int *kl, int *ku, float *ab, int *iab, int *jab, int *descab, int *ipiv, int *info);
FBR_EXPORT void psgbtrf(int *n, int *kl, int *ku, float *ab, int *iab, int *jab, int *descab, int *ipiv, int *info);
FBR_EXPORT void pdgbtrf_(int *n, int *kl, int *ku, double *ab, int *iab, int *jab, int *descab, int *ipiv, int *info);
FBR_EXPORT void pdgbtrf(int *n, int *kl, int *ku, double *ab, int *iab, int *jab, int *descab, int *ipiv, int *info);
FBR_EXPORT void pcgbtrf_(int *n, int *kl, int *ku, float _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, int *info);
FBR_EXPORT void pcgbtrf(int *n, int *kl, int *ku, float _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, int *info);
FBR_EXPORT void pzgbtrf_(int *n, int *kl, int *ku, double _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, int *info);
FBR_EXPORT void pzgbtrf(int *n, int *kl, int *ku, double _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, int *info);
FBR_EXPORT void psgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs, float *ab, int *iab, int *jab, int *descab, int *ipiv, float *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void psgbtrs(const char *trans, int *n, int *kl, int *ku, int *nrhs, float *ab, int *iab, int *jab, int *descab, int *ipiv, float *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pdgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs, double *ab, int *iab, int *jab, int *descab, int *ipiv, double *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pdgbtrs(const char *trans, int *n, int *kl, int *ku, int *nrhs, double *ab, int *iab, int *jab, int *descab, int *ipiv, double *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pcgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pcgbtrs(const char *trans, int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pzgbtrs_(const char *trans, int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pzgbtrs(const char *trans, int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *iab, int *jab, int *descab, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void psormqr_(const char *side, const char *trans, int *m, int *n, int *k, const float *a, int *ia, int *ja, int *desca, const float *tau, float *c, int *ic, int *jc, int *descc, float *work, int *lwork, int *info);
FBR_EXPORT void psormqr(const char *side, const char *trans, int *m, int *n, int *k, const float *a, int *ia, int *ja, int *desca, const float *tau, float *c, int *ic, int *jc, int *descc, float *work, int *lwork, int *info);
FBR_EXPORT void pdormqr_(const char *side, const char *trans, int *m, int *n, int *k, const double *a, int *ia, int *ja, int *desca, const double *tau, double *c, int *ic, int *jc, int *descc, double *work, int *lwork, int *info);
FBR_EXPORT void pdormqr(const char *side, const char *trans, int *m, int *n, int *k, const double *a, int *ia, int *ja, int *desca, const double *tau, double *c, int *ic, int *jc, int *descc, double *work, int *lwork, int *info);
FBR_EXPORT void pcunmqr_(const char *side, const char *trans, int *m, int *n, int *k, const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *tau, float _Complex *c, int *ic, int *jc, int *descc, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pcunmqr(const char *side, const char *trans, int *m, int *n, int *k, const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *tau, float _Complex *c, int *ic, int *jc, int *descc, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzunmqr_(const char *side, const char *trans, int *m, int *n, int *k, const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *tau, double _Complex *c, int *ic, int *jc, int *descc, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzunmqr(const char *side, const char *trans, int *m, int *n, int *k, const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *tau, double _Complex *c, int *ic, int *jc, int *descc, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pstrcon_(const char *norm, const char *uplo, const char *diag, int *n, const float *a, int *ia, int *ja, int *desca, float *rcond, float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pstrcon(const char *norm, const char *uplo, const char *diag, int *n, const float *a, int *ia, int *ja, int *desca, float *rcond, float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pdtrcon_(const char *norm, const char *uplo, const char *diag, int *n, const double *a, int *ia, int *ja, int *desca, double *rcond, double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pdtrcon(const char *norm, const char *uplo, const char *diag, int *n, const double *a, int *ia, int *ja, int *desca, double *rcond, double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pctrcon_(const char *norm, const char *uplo, const char *diag, int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *rcond, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
FBR_EXPORT void pctrcon(const char *norm, const char *uplo, const char *diag, int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *rcond, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
FBR_EXPORT void pztrcon_(const char *norm, const char *uplo, const char *diag, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *rcond, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
FBR_EXPORT void pztrcon(const char *norm, const char *uplo, const char *diag, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *rcond, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
FBR_EXPORT void pstrrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const float *a, int *ia, int *ja, int *desca, const float *b, int *ib, int *jb, int *descb, const float *x, int *ix, int *jx, int *descx, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pstrrfs(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const float *a, int *ia, int *ja, int *desca, const float *b, int *ib, int *jb, int *descb, const float *x, int *ix, int *jx, int *descx, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pdtrrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const double *a, int *ia, int *ja, int *desca, const double *b, int *ib, int *jb, int *descb, const double *x, int *ix, int *jx, int *descx, double *ferr, double *berr, double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pdtrrfs(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const double *a, int *ia, int *ja, int *desca, const double *b, int *ib, int *jb, int *descb, const double *x, int *ix, int *jx, int *descx, double *ferr, double *berr, double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pctrrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *b, int *ib, int *jb, int *descb, const float _Complex *x, int *ix, int *jx, int *descx, float *ferr, float *berr, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
FBR_EXPORT void pctrrfs(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *b, int *ib, int *jb, int *descb, const float _Complex *x, int *ix, int *jx, int *descx, float *ferr, float *berr, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
FBR_EXPORT void pztrrfs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *b, int *ib, int *jb, int *descb, const double _Complex *x, int *ix, int *jx, int *descx, double *ferr, double *berr, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
FBR_EXPORT void pztrrfs(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs, const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *b, int *ib, int *jb, int *descb, const double _Complex *x, int *ix, int *jx, int *descx, double *ferr, double *berr, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
FBR_EXPORT void pstrtri_(const char *uplo, const char *diag, int *n, float *a, int *ia, int *ja, int *desca, int *info);
FBR_EXPORT void pstrtri(const char *uplo, const char *diag, int *n, float *a, int *ia, int *ja, int *desca, int *info);
FBR_EXPORT void pdtrtri_(const char *uplo, const char *diag, int *n, double *a, int *ia, int *ja, int *desca, int *info);
FBR_EXPORT void pdtrtri(const char *uplo, const char *diag, int *n, double *a, int *ia, int *ja, int *desca, int *info);
FBR_EXPORT void pctrtri_(const char *uplo, const char *diag, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info);
FBR_EXPORT void pctrtri(const char *uplo, const char *diag, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info);
FBR_EXPORT void pztrtri_(const char *uplo, const char *diag, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info);
FBR_EXPORT void pztrtri(const char *uplo, const char *diag, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info);
FBR_EXPORT void pstzrzf_(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void pstzrzf(int *m, int *n, float *a, int *ia, int *ja, int *desca, float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void pdtzrzf_(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork, int *info);
FBR_EXPORT void pdtzrzf(int *m, int *n, double *a, int *ia, int *ja, int *desca, double *tau, double *work, int *lwork, int *info);
FBR_EXPORT void pctzrzf_(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pctzrzf(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *tau, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pztzrzf_(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pztzrzf(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *tau, double _Complex *work, int *lwork, int *info);


/* Batch 10a: Sym/Herm equilibration + eigenvalue routines */
FBR_EXPORT void pssyequb_(const char *uplo, int *n, const float *a, int *ia, int *ja, int *desca, float *s, float *scond, float *amax, float *work, int *info);
FBR_EXPORT void pssyequb(const char *uplo, int *n, const float *a, int *ia, int *ja, int *desca, float *s, float *scond, float *amax, float *work, int *info);
FBR_EXPORT void pdsyequb_(const char *uplo, int *n, const double *a, int *ia, int *ja, int *desca, double *s, double *scond, double *amax, double *work, int *info);
FBR_EXPORT void pdsyequb(const char *uplo, int *n, const double *a, int *ia, int *ja, int *desca, double *s, double *scond, double *amax, double *work, int *info);
FBR_EXPORT void pcheequb_(const char *uplo, int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *s, float *scond, float *amax, float _Complex *work, int *info);
FBR_EXPORT void pcheequb(const char *uplo, int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *s, float *scond, float *amax, float _Complex *work, int *info);
FBR_EXPORT void pzheequb_(const char *uplo, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *s, double *scond, double *amax, double _Complex *work, int *info);
FBR_EXPORT void pzheequb(const char *uplo, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *s, double *scond, double *amax, double _Complex *work, int *info);
FBR_EXPORT void pssyevd_(const char *jobz, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *w, float *z, int *iz, int *jz, int *descz, float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pssyevd(const char *jobz, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *w, float *z, int *iz, int *jz, int *descz, float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pdsyevd_(const char *jobz, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *w, double *z, int *iz, int *jz, int *descz, double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pdsyevd(const char *jobz, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *w, double *z, int *iz, int *jz, int *descz, double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pcheevd_(const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *w, float _Complex *z, int *iz, int *jz, int *descz, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pcheevd(const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *w, float _Complex *z, int *iz, int *jz, int *descz, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pzheevd_(const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *w, double _Complex *z, int *iz, int *jz, int *descz, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pzheevd(const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *w, double _Complex *z, int *iz, int *jz, int *descz, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pssyevx_(const char *jobz, const char *range, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, int *nz, float *w, float *orfac, float *z, int *iz, int *jz, int *descz, float *work, int *lwork, int *iwork, int *liwork, int *ifail, int *iclustr, float *gap, int *info);
FBR_EXPORT void pssyevx(const char *jobz, const char *range, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, int *nz, float *w, float *orfac, float *z, int *iz, int *jz, int *descz, float *work, int *lwork, int *iwork, int *liwork, int *ifail, int *iclustr, float *gap, int *info);
FBR_EXPORT void pdsyevx_(const char *jobz, const char *range, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, int *nz, double *w, double *orfac, double *z, int *iz, int *jz, int *descz, double *work, int *lwork, int *iwork, int *liwork, int *ifail, int *iclustr, double *gap, int *info);
FBR_EXPORT void pdsyevx(const char *jobz, const char *range, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, int *nz, double *w, double *orfac, double *z, int *iz, int *jz, int *descz, double *work, int *lwork, int *iwork, int *liwork, int *ifail, int *iclustr, double *gap, int *info);
FBR_EXPORT void pcheevx_(const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, int *nz, float *w, float *orfac, float _Complex *z, int *iz, int *jz, int *descz, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *ifail, int *iclustr, float *gap, int *info);
FBR_EXPORT void pcheevx(const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *vl, float *vu, int *il, int *iu, float *abstol, int *m, int *nz, float *w, float *orfac, float _Complex *z, int *iz, int *jz, int *descz, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *iwork, int *liwork, int *ifail, int *iclustr, float *gap, int *info);
FBR_EXPORT void pzheevx_(const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, int *nz, double *w, double *orfac, double _Complex *z, int *iz, int *jz, int *descz, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *ifail, int *iclustr, double *gap, int *info);
FBR_EXPORT void pzheevx(const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *vl, double *vu, int *il, int *iu, double *abstol, int *m, int *nz, double *w, double *orfac, double _Complex *z, int *iz, int *jz, int *descz, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *iwork, int *liwork, int *ifail, int *iclustr, double *gap, int *info);
FBR_EXPORT void pssygst_(int *itype, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, float *scale, int *info);
FBR_EXPORT void pssygst(int *itype, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, float *scale, int *info);
FBR_EXPORT void pdsygst_(int *itype, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, double *scale, int *info);
FBR_EXPORT void pdsygst(int *itype, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, double *scale, int *info);
FBR_EXPORT void pchegst_(int *itype, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *scale, int *info);
FBR_EXPORT void pchegst(int *itype, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *scale, int *info);
FBR_EXPORT void pzhegst_(int *itype, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *scale, int *info);
FBR_EXPORT void pzhegst(int *itype, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *scale, int *info);
FBR_EXPORT void pssygv_(int *itype, const char *jobz, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, float *w, float *work, int *lwork, int *info);
FBR_EXPORT void pssygv(int *itype, const char *jobz, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, float *w, float *work, int *lwork, int *info);
FBR_EXPORT void pdsygv_(int *itype, const char *jobz, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, double *w, double *work, int *lwork, int *info);
FBR_EXPORT void pdsygv(int *itype, const char *jobz, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, double *w, double *work, int *lwork, int *info);
FBR_EXPORT void pchegv_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *w, float _Complex *work, int *lwork, float *rwork, int *info);
FBR_EXPORT void pchegv(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *w, float _Complex *work, int *lwork, float *rwork, int *info);
FBR_EXPORT void pzhegv_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *w, double _Complex *work, int *lwork, double *rwork, int *info);
FBR_EXPORT void pzhegv(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *w, double _Complex *work, int *lwork, double *rwork, int *info);


/* Batch 10b: Sym/Herm solve/factor + complex-sym variants */
FBR_EXPORT void pssysv_(const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, int *ipiv, float *b, int *ib, int *jb, int *descb, float *work, int *lwork, int *info);
FBR_EXPORT void pssysv(const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, int *ipiv, float *b, int *ib, int *jb, int *descb, float *work, int *lwork, int *info);
FBR_EXPORT void pdsysv_(const char *uplo, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, int *ipiv, double *b, int *ib, int *jb, int *descb, double *work, int *lwork, int *info);
FBR_EXPORT void pdsysv(const char *uplo, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, int *ipiv, double *b, int *ib, int *jb, int *descb, double *work, int *lwork, int *info);
FBR_EXPORT void pchesv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pchesv(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzhesv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzhesv(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pcsysv_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pcsysv(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzsysv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzsysv(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pssytrf_(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *ipiv, float *work, int *lwork, int *info);
FBR_EXPORT void pssytrf(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *ipiv, float *work, int *lwork, int *info);
FBR_EXPORT void pdsytrf_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *ipiv, double *work, int *lwork, int *info);
FBR_EXPORT void pdsytrf(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *ipiv, double *work, int *lwork, int *info);
FBR_EXPORT void pchetrf_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pchetrf(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzhetrf_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzhetrf(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pcsytrf_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pcsytrf(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzsytrf_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzsytrf(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pssytrs_(const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, int *ipiv, float *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pssytrs(const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, int *ipiv, float *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pdsytrs_(const char *uplo, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, int *ipiv, double *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pdsytrs(const char *uplo, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, int *ipiv, double *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pchetrs_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pchetrs(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pzhetrs_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pzhetrs(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pcsytrs_(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pcsytrs(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pzsytrs_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pzsytrs(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pcsytrd_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *d, float *e, float _Complex *tau, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pcsytrd(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *d, float *e, float _Complex *tau, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzsytrd_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *d, double *e, double _Complex *tau, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzsytrd(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *d, double *e, double _Complex *tau, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pcsygst_(int *itype, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *scale, int *info);
FBR_EXPORT void pcsygst(int *itype, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *scale, int *info);
FBR_EXPORT void pzsygst_(int *itype, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *scale, int *info);
FBR_EXPORT void pzsygst(int *itype, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *scale, int *info);
FBR_EXPORT void pcsygv_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *w, float _Complex *work, int *lwork, float *rwork, int *info);
FBR_EXPORT void pcsygv(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *w, float _Complex *work, int *lwork, float *rwork, int *info);
FBR_EXPORT void pzsygv_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *w, double _Complex *work, int *lwork, double *rwork, int *info);
FBR_EXPORT void pzsygv(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *w, double _Complex *work, int *lwork, double *rwork, int *info);
FBR_EXPORT void pcsygvd_(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja,
                         int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *w, float _Complex *z,
                         int *iz, int *jz, int *descz, float _Complex *work, int *lwork, float *rwork, int *lrwork,
                         int *iwork, int *liwork, int *info);
FBR_EXPORT void pcsygvd(int *itype, const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja,
                        int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *w, float _Complex *z,
                        int *iz, int *jz, int *descz, float _Complex *work, int *lwork, float *rwork, int *lrwork,
                        int *iwork, int *liwork, int *info);
FBR_EXPORT void pzsygvd_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja,
                         int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *w, double _Complex *z,
                         int *iz, int *jz, int *descz, double _Complex *work, int *lwork, double *rwork, int *lrwork,
                         int *iwork, int *liwork, int *info);
FBR_EXPORT void pzsygvd(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja,
                        int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *w, double _Complex *z,
                        int *iz, int *jz, int *descz, double _Complex *work, int *lwork, double *rwork, int *lrwork,
                        int *iwork, int *liwork, int *info);
FBR_EXPORT void pcsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a,
                         int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *vl,
                         float *vu, int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z, int *iz,
                         int *jz, int *descz, float *orfac, float _Complex *work, int *lwork, float *rwork, int *lrwork,
                         int *iwork, int *liwork, int *ifail, int *iclustr, float *gap, int *info);
FBR_EXPORT void pcsygvx(int *itype, const char *jobz, const char *range, const char *uplo, int *n, float _Complex *a,
                        int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float *vl,
                        float *vu, int *il, int *iu, float *abstol, int *m, float *w, float _Complex *z, int *iz,
                        int *jz, int *descz, float *orfac, float _Complex *work, int *lwork, float *rwork, int *lrwork,
                        int *iwork, int *liwork, int *ifail, int *iclustr, float *gap, int *info);
FBR_EXPORT void pzsygvx_(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a,
                         int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *vl,
                         double *vu, int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z, int *iz,
                         int *jz, int *descz, double *orfac, double _Complex *work, int *lwork, double *rwork,
                         int *lrwork, int *iwork, int *liwork, int *ifail, int *iclustr, double *gap, int *info);
FBR_EXPORT void pzsygvx(int *itype, const char *jobz, const char *range, const char *uplo, int *n, double _Complex *a,
                        int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *vl,
                        double *vu, int *il, int *iu, double *abstol, int *m, double *w, double _Complex *z, int *iz,
                        int *jz, int *descz, double *orfac, double _Complex *work, int *lwork, double *rwork,
                        int *lrwork, int *iwork, int *liwork, int *ifail, int *iclustr, double *gap, int *info);

/* Batch 10c: Positive-definite band/dense routines */
FBR_EXPORT void pspbsv_(const char *uplo, int *n, int *kd, int *nrhs, float *ab, int *iab, int *jab, int *descab, float *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pspbsv(const char *uplo, int *n, int *kd, int *nrhs, float *ab, int *iab, int *jab, int *descab, float *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pdpbsv_(const char *uplo, int *n, int *kd, int *nrhs, double *ab, int *iab, int *jab, int *descab, double *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pdpbsv(const char *uplo, int *n, int *kd, int *nrhs, double *ab, int *iab, int *jab, int *descab, double *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pcpbsv_(const char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *iab, int *jab, int *descab, float _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pcpbsv(const char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *iab, int *jab, int *descab, float _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pzpbsv_(const char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *iab, int *jab, int *descab, double _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pzpbsv(const char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *iab, int *jab, int *descab, double _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pspbtrf_(const char *uplo, int *n, int *kd, float *ab, int *iab, int *jab, int *descab, int *info);
FBR_EXPORT void pspbtrf(const char *uplo, int *n, int *kd, float *ab, int *iab, int *jab, int *descab, int *info);
FBR_EXPORT void pdpbtrf_(const char *uplo, int *n, int *kd, double *ab, int *iab, int *jab, int *descab, int *info);
FBR_EXPORT void pdpbtrf(const char *uplo, int *n, int *kd, double *ab, int *iab, int *jab, int *descab, int *info);
FBR_EXPORT void pcpbtrf_(const char *uplo, int *n, int *kd, float _Complex *ab, int *iab, int *jab, int *descab, int *info);
FBR_EXPORT void pcpbtrf(const char *uplo, int *n, int *kd, float _Complex *ab, int *iab, int *jab, int *descab, int *info);
FBR_EXPORT void pzpbtrf_(const char *uplo, int *n, int *kd, double _Complex *ab, int *iab, int *jab, int *descab, int *info);
FBR_EXPORT void pzpbtrf(const char *uplo, int *n, int *kd, double _Complex *ab, int *iab, int *jab, int *descab, int *info);
FBR_EXPORT void pspbtrs_(const char *uplo, int *n, int *kd, int *nrhs, float *ab, int *iab, int *jab, int *descab, float *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pspbtrs(const char *uplo, int *n, int *kd, int *nrhs, float *ab, int *iab, int *jab, int *descab, float *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pdpbtrs_(const char *uplo, int *n, int *kd, int *nrhs, double *ab, int *iab, int *jab, int *descab, double *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pdpbtrs(const char *uplo, int *n, int *kd, int *nrhs, double *ab, int *iab, int *jab, int *descab, double *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pcpbtrs_(const char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *iab, int *jab, int *descab, float _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pcpbtrs(const char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *iab, int *jab, int *descab, float _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pzpbtrs_(const char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *iab, int *jab, int *descab, double _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pzpbtrs(const char *uplo, int *n, int *kd, int *nrhs, double _Complex *ab, int *iab, int *jab, int *descab, double _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pspocon_(const char *uplo, int *n, const float *a, int *ia, int *ja, int *desca, float *anorm, float *rcond, float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pspocon(const char *uplo, int *n, const float *a, int *ia, int *ja, int *desca, float *anorm, float *rcond, float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pdpocon_(const char *uplo, int *n, const double *a, int *ia, int *ja, int *desca, double *anorm, double *rcond, double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pdpocon(const char *uplo, int *n, const double *a, int *ia, int *ja, int *desca, double *anorm, double *rcond, double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pcpocon_(const char *uplo, int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *anorm, float *rcond, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
FBR_EXPORT void pcpocon(const char *uplo, int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *anorm, float *rcond, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
FBR_EXPORT void pzpocon_(const char *uplo, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *anorm, double *rcond, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
FBR_EXPORT void pzpocon(const char *uplo, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *anorm, double *rcond, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
FBR_EXPORT void pspoequ_(int *n, const float *a, int *ia, int *ja, int *desca, float *s, float *scond, float *amax, int *info);
FBR_EXPORT void pspoequ(int *n, const float *a, int *ia, int *ja, int *desca, float *s, float *scond, float *amax, int *info);
FBR_EXPORT void pdpoequ_(int *n, const double *a, int *ia, int *ja, int *desca, double *s, double *scond, double *amax, int *info);
FBR_EXPORT void pdpoequ(int *n, const double *a, int *ia, int *ja, int *desca, double *s, double *scond, double *amax, int *info);
FBR_EXPORT void pcpoequ_(int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *s, float *scond, float *amax, int *info);
FBR_EXPORT void pcpoequ(int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *s, float *scond, float *amax, int *info);
FBR_EXPORT void pzpoequ_(int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *s, double *scond, double *amax, int *info);
FBR_EXPORT void pzpoequ(int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *s, double *scond, double *amax, int *info);
FBR_EXPORT void psporfs_(const char *uplo, int *n, int *nrhs, const float *a, int *ia, int *ja, int *desca, const float *af, int *iaf, int *jaf, int *descaf, const float *b, int *ib, int *jb, int *descb, float *x, int *ix, int *jx, int *descx, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void psporfs(const char *uplo, int *n, int *nrhs, const float *a, int *ia, int *ja, int *desca, const float *af, int *iaf, int *jaf, int *descaf, const float *b, int *ib, int *jb, int *descb, float *x, int *ix, int *jx, int *descx, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pdporfs_(const char *uplo, int *n, int *nrhs, const double *a, int *ia, int *ja, int *desca, const double *af, int *iaf, int *jaf, int *descaf, const double *b, int *ib, int *jb, int *descb, double *x, int *ix, int *jx, int *descx, double *ferr, double *berr, double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pdporfs(const char *uplo, int *n, int *nrhs, const double *a, int *ia, int *ja, int *desca, const double *af, int *iaf, int *jaf, int *descaf, const double *b, int *ib, int *jb, int *descb, double *x, int *ix, int *jx, int *descx, double *ferr, double *berr, double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pcporfs_(const char *uplo, int *n, int *nrhs, const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *af, int *iaf, int *jaf, int *descaf, const float _Complex *b, int *ib, int *jb, int *descb, float _Complex *x, int *ix, int *jx, int *descx, float *ferr, float *berr, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
FBR_EXPORT void pcporfs(const char *uplo, int *n, int *nrhs, const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *af, int *iaf, int *jaf, int *descaf, const float _Complex *b, int *ib, int *jb, int *descb, float _Complex *x, int *ix, int *jx, int *descx, float *ferr, float *berr, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
FBR_EXPORT void pzporfs_(const char *uplo, int *n, int *nrhs, const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *af, int *iaf, int *jaf, int *descaf, const double _Complex *b, int *ib, int *jb, int *descb, double _Complex *x, int *ix, int *jx, int *descx, double *ferr, double *berr, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
FBR_EXPORT void pzporfs(const char *uplo, int *n, int *nrhs, const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *af, int *iaf, int *jaf, int *descaf, const double _Complex *b, int *ib, int *jb, int *descb, double _Complex *x, int *ix, int *jx, int *descx, double *ferr, double *berr, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
FBR_EXPORT void psposvx_(const char *fact, const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, float *af, int *iaf, int *jaf, int *descaf, char *equed, float *s, float *b, int *ib, int *jb, int *descb, float *x, int *ix, int *jx, int *descx, float *rcond, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void psposvx(const char *fact, const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, float *af, int *iaf, int *jaf, int *descaf, char *equed, float *s, float *b, int *ib, int *jb, int *descb, float *x, int *ix, int *jx, int *descx, float *rcond, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pdposvx_(const char *fact, const char *uplo, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, double *af, int *iaf, int *jaf, int *descaf, char *equed, double *s, double *b, int *ib, int *jb, int *descb, double *x, int *ix, int *jx, int *descx, double *rcond, double *ferr, double *berr, double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pdposvx(const char *fact, const char *uplo, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, double *af, int *iaf, int *jaf, int *descaf, char *equed, double *s, double *b, int *ib, int *jb, int *descb, double *x, int *ix, int *jx, int *descx, double *rcond, double *ferr, double *berr, double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pcposvx_(const char *fact, const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *af, int *iaf, int *jaf, int *descaf, char *equed, float *s, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *x, int *ix, int *jx, int *descx, float *rcond, float *ferr, float *berr, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
FBR_EXPORT void pcposvx(const char *fact, const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *af, int *iaf, int *jaf, int *descaf, char *equed, float *s, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *x, int *ix, int *jx, int *descx, float *rcond, float *ferr, float *berr, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
FBR_EXPORT void pzposvx_(const char *fact, const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *af, int *iaf, int *jaf, int *descaf, char *equed, double *s, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *x, int *ix, int *jx, int *descx, double *rcond, double *ferr, double *berr, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
FBR_EXPORT void pzposvx(const char *fact, const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *af, int *iaf, int *jaf, int *descaf, char *equed, double *s, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *x, int *ix, int *jx, int *descx, double *rcond, double *ferr, double *berr, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
FBR_EXPORT void pspotri_(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *info);
FBR_EXPORT void pspotri(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *info);
FBR_EXPORT void pdpotri_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *info);
FBR_EXPORT void pdpotri(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *info);
FBR_EXPORT void pcpotri_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info);
FBR_EXPORT void pcpotri(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info);
FBR_EXPORT void pzpotri_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info);
FBR_EXPORT void pzpotri(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info);


/* Batch 10d: Packed pos-def + pos-def tridiagonal routines */
FBR_EXPORT void psppsv_(const char *uplo, int *n, int *nrhs, float *ap, int *iap, int *jap, int *descap, float *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void psppsv(const char *uplo, int *n, int *nrhs, float *ap, int *iap, int *jap, int *descap, float *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pdppsv_(const char *uplo, int *n, int *nrhs, double *ap, int *iap, int *jap, int *descap, double *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pdppsv(const char *uplo, int *n, int *nrhs, double *ap, int *iap, int *jap, int *descap, double *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pcppsv_(const char *uplo, int *n, int *nrhs, float _Complex *ap, int *iap, int *jap, int *descap, float _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pcppsv(const char *uplo, int *n, int *nrhs, float _Complex *ap, int *iap, int *jap, int *descap, float _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pzppsv_(const char *uplo, int *n, int *nrhs, double _Complex *ap, int *iap, int *jap, int *descap, double _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pzppsv(const char *uplo, int *n, int *nrhs, double _Complex *ap, int *iap, int *jap, int *descap, double _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void psptsv_(int *n, int *nrhs, float *d, float *e, int *je, float *b, int *ib, int *jb, int *descb, float *work, int *lwork, int *info);
FBR_EXPORT void psptsv(int *n, int *nrhs, float *d, float *e, int *je, float *b, int *ib, int *jb, int *descb, float *work, int *lwork, int *info);
FBR_EXPORT void pdptsv_(int *n, int *nrhs, double *d, double *e, int *je, double *b, int *ib, int *jb, int *descb, double *work, int *lwork, int *info);
FBR_EXPORT void pdptsv(int *n, int *nrhs, double *d, double *e, int *je, double *b, int *ib, int *jb, int *descb, double *work, int *lwork, int *info);
FBR_EXPORT void pcptsv_(int *n, int *nrhs, float *d, float _Complex *e, int *je, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pcptsv(int *n, int *nrhs, float *d, float _Complex *e, int *je, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzptsv_(int *n, int *nrhs, double *d, double _Complex *e, int *je, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzptsv(int *n, int *nrhs, double *d, double _Complex *e, int *je, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pspttrf_(int *n, float *d, float *e, int *info);
FBR_EXPORT void pspttrf(int *n, float *d, float *e, int *info);
FBR_EXPORT void pdpttrf_(int *n, double *d, double *e, int *info);
FBR_EXPORT void pdpttrf(int *n, double *d, double *e, int *info);
FBR_EXPORT void pcpttrf_(int *n, float *d, float _Complex *e, int *info);
FBR_EXPORT void pcpttrf(int *n, float *d, float _Complex *e, int *info);
FBR_EXPORT void pzpttrf_(int *n, double *d, double _Complex *e, int *info);
FBR_EXPORT void pzpttrf(int *n, double *d, double _Complex *e, int *info);
FBR_EXPORT void pspttrs_(int *n, int *nrhs, const float *d, const float *e, int *je, float *b, int *ib, int *jb, int *descb, float *work, int *lwork, int *info);
FBR_EXPORT void pspttrs(int *n, int *nrhs, const float *d, const float *e, int *je, float *b, int *ib, int *jb, int *descb, float *work, int *lwork, int *info);
FBR_EXPORT void pdpttrs_(int *n, int *nrhs, const double *d, const double *e, int *je, double *b, int *ib, int *jb, int *descb, double *work, int *lwork, int *info);
FBR_EXPORT void pdpttrs(int *n, int *nrhs, const double *d, const double *e, int *je, double *b, int *ib, int *jb, int *descb, double *work, int *lwork, int *info);
FBR_EXPORT void pcpttrs_(const char *uplo, int *n, int *nrhs, const float *d, const float _Complex *e, int *je, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pcpttrs(const char *uplo, int *n, int *nrhs, const float *d, const float _Complex *e, int *je, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzpttrs_(const char *uplo, int *n, int *nrhs, const double *d, const double _Complex *e, int *je, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzpttrs(const char *uplo, int *n, int *nrhs, const double *d, const double _Complex *e, int *je, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *work, int *lwork, int *info);


/* Auto-generated no-underscore ScaLAPACK C aliases */
FBR_EXPORT void pcamax(int *n, float *amax, int *indx, const float _Complex *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pcasum(int *n, float *asum, const float _Complex *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pcaxpy(int *n, float _Complex *alpha, const float _Complex *x, int *ix, int *jx, int *descx, int *incx, float _Complex *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pccopy(int *n, const float _Complex *x, int *ix, int *jx, int *descx, int *incx, float _Complex *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pcgecon(const char *norm, int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *anorm, float *rcond, float _Complex *work, int *lwork, float *rwork, int *info);
FBR_EXPORT void pcgeequ(int *m, int *n, const float _Complex *a, int *ia, int *ja, int *desca, float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);
FBR_EXPORT void pcgels(const char *trans, int *m, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pcgemm(const char *transa, const char *transb, int *m, int *n, int *k, float _Complex *alpha, const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *b, int *ib, int *jb, int *descb, float _Complex *beta, float _Complex *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pcgemv(const char *trans, int *m, int *n, float _Complex *alpha, const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *x, int *ix, int *jx, int *descx, int *incx, float _Complex *beta, float _Complex *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pcgerfs(const char *trans, int *n, int *nrhs, const float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *af, int *iaf, int *jaf, int *descaf, int *ipiv, const float _Complex *b, int *ib, int *jb, int *descb, float _Complex *x, int *ix, int *jx, int *descx, float *ferr, float *berr, float _Complex *work, int *lwork, float *rwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pcgesv(int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pcgesvd(const char *jobu, const char *jobvt, int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *s, float _Complex *u, int *iu, int *ju, int *descu, float _Complex *vt, int *ivt, int *jvt, int *descvt, float _Complex *work, int *lwork, float *rwork, int *info);
FBR_EXPORT void pcgetrf(int *m, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, int *info);
FBR_EXPORT void pcgetri(int *n, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pcgetrs(const char *trans, int *n, int *nrhs, const float _Complex *a, int *ia, int *ja, int *desca, int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pcheev(const char *jobz, const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *w, float _Complex *z, int *iz, int *jz, int *descz, float _Complex *work, int *lwork, float *rwork, int *lrwork, int *info);
FBR_EXPORT void pchetrd(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, float *d, float *e, float _Complex *tau, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pcnrm2(int *n, float *norm, const float _Complex *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pcposv(const char *uplo, int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pcpotrf(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info);
FBR_EXPORT void pcpotrs(const char *uplo, int *n, int *nrhs, const float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pcscal(int *n, float _Complex *alpha, float _Complex *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pcswap(int *n, float _Complex *x, int *ix, int *jx, int *descx, int *incx, float _Complex *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pctrmm(const char *side, const char *uplo, const char *trans, const char *diag, int *m, int *n, float _Complex *alpha, const float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb);
FBR_EXPORT void pctrmv(const char *uplo, const char *trans, const char *diag, int *n, const float _Complex *a, int *ia, int *ja, int *desca, float _Complex *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pctrsm(const char *side, const char *uplo, const char *trans, const char *diag, int *m, int *n, float _Complex *alpha, const float _Complex *a, int *ia, int *ja, int *desca, float _Complex *b, int *ib, int *jb, int *descb);
FBR_EXPORT void pctrsv(const char *uplo, const char *trans, const char *diag, int *n, const float _Complex *a, int *ia, int *ja, int *desca, float _Complex *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pcungqr(int *m, int *n, int *k, float _Complex *a, int *ia, int *ja, int *desca, const float _Complex *tau, float _Complex *work, int *lwork, int *info);
FBR_EXPORT void pdamax(int *n, double *amax, int *indx, const double *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pdasum(int *n, double *asum, const double *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pdaxpy(int *n, double *alpha, const double *x, int *ix, int *jx, int *descx, int *incx, double *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pdcopy(int *n, const double *x, int *ix, int *jx, int *descx, int *incx, double *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pddot(int *n, double *dot, const double *x, int *ix, int *jx, int *descx, int *incx, const double *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pdgecon(const char *norm, int *n, const double *a, int *ia, int *ja, int *desca, double *anorm, double *rcond, double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pdgeequ(int *m, int *n, const double *a, int *ia, int *ja, int *desca, double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);
FBR_EXPORT void pdgels(const char *trans, int *m, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, double *work, int *lwork, int *info);
FBR_EXPORT void pdgemm(const char *transa, const char *transb, int *m, int *n, int *k, double *alpha, const double *a, int *ia, int *ja, int *desca, const double *b, int *ib, int *jb, int *descb, double *beta, double *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pdgemv(const char *trans, int *m, int *n, double *alpha, const double *a, int *ia, int *ja, int *desca, const double *x, int *ix, int *jx, int *descx, int *incx, double *beta, double *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pdger(int *m, int *n, double *alpha, const double *x, int *ix, int *jx, int *descx, int *incx, const double *y, int *iy, int *jy, int *descy, int *incy, double *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pdgerfs(const char *trans, int *n, int *nrhs, const double *a, int *ia, int *ja, int *desca, const double *af, int *iaf, int *jaf, int *descaf, int *ipiv, const double *b, int *ib, int *jb, int *descb, double *x, int *ix, int *jx, int *descx, double *ferr, double *berr, double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pdgesv(int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, int *ipiv, double *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pdgesvd(const char *jobu, const char *jobvt, int *m, int *n, double *a, int *ia, int *ja, int *desca, double *s, double *u, int *iu, int *ju, int *descu, double *vt, int *ivt, int *jvt, int *descvt, double *work, int *lwork, int *info);
FBR_EXPORT void pdgetrf(int *m, int *n, double *a, int *ia, int *ja, int *desca, int *ipiv, int *info);
FBR_EXPORT void pdgetri(int *n, double *a, int *ia, int *ja, int *desca, int *ipiv, double *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pdgetrs(const char *trans, int *n, int *nrhs, const double *a, int *ia, int *ja, int *desca, int *ipiv, double *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pdnrm2(int *n, double *norm, const double *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pdorgqr(int *m, int *n, int *k, double *a, int *ia, int *ja, int *desca, const double *tau, double *work, int *lwork, int *info);
FBR_EXPORT void pdposv(const char *uplo, int *n, int *nrhs, double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pdpotrf(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *info);
FBR_EXPORT void pdpotrs(const char *uplo, int *n, int *nrhs, const double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pdscal(int *n, double *alpha, double *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pdswap(int *n, double *x, int *ix, int *jx, int *descx, int *incx, double *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pdsyev(const char *jobz, const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *w, double *z, int *iz, int *jz, int *descz, double *work, int *lwork, int *info);
FBR_EXPORT void pdsymm(const char *side, const char *uplo, int *m, int *n, double *alpha, const double *a, int *ia, int *ja, int *desca, const double *b, int *ib, int *jb, int *descb, double *beta, double *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pdsymv(const char *uplo, int *n, double *alpha, const double *a, int *ia, int *ja, int *desca, const double *x, int *ix, int *jx, int *descx, int *incx, double *beta, double *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pdsyr(const char *uplo, int *n, double *alpha, const double *x, int *ix, int *jx, int *descx, int *incx, double *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pdsyr2(const char *uplo, int *n, double *alpha, const double *x, int *ix, int *jx, int *descx, int *incx, const double *y, int *iy, int *jy, int *descy, int *incy, double *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pdsyr2k(const char *uplo, const char *trans, int *n, int *k, double *alpha, const double *a, int *ia, int *ja, int *desca, const double *b, int *ib, int *jb, int *descb, double *beta, double *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pdsyrk(const char *uplo, const char *trans, int *n, int *k, double *alpha, const double *a, int *ia, int *ja, int *desca, double *beta, double *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pdsytrd(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, double *d, double *e, double *tau, double *work, int *lwork, int *info);
FBR_EXPORT void pdtrmm(const char *side, const char *uplo, const char *trans, const char *diag, int *m, int *n, double *alpha, const double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb);
FBR_EXPORT void pdtrmv(const char *uplo, const char *trans, const char *diag, int *n, const double *a, int *ia, int *ja, int *desca, double *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pdtrsm(const char *side, const char *uplo, const char *trans, const char *diag, int *m, int *n, double *alpha, const double *a, int *ia, int *ja, int *desca, double *b, int *ib, int *jb, int *descb);
FBR_EXPORT void pdtrsv(const char *uplo, const char *trans, const char *diag, int *n, const double *a, int *ia, int *ja, int *desca, double *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void psamax(int *n, float *amax, int *indx, const float *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void psasum(int *n, float *asum, const float *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void psaxpy(int *n, float *alpha, const float *x, int *ix, int *jx, int *descx, int *incx, float *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pscopy(int *n, const float *x, int *ix, int *jx, int *descx, int *incx, float *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void psdot(int *n, float *dot, const float *x, int *ix, int *jx, int *descx, int *incx, const float *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void psgecon(const char *norm, int *n, const float *a, int *ia, int *ja, int *desca, float *anorm, float *rcond, float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void psgeequ(int *m, int *n, const float *a, int *ia, int *ja, int *desca, float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);
FBR_EXPORT void psgels(const char *trans, int *m, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, float *work, int *lwork, int *info);
FBR_EXPORT void psgemm(const char *transa, const char *transb, int *m, int *n, int *k, float *alpha, const float *a, int *ia, int *ja, int *desca, const float *b, int *ib, int *jb, int *descb, float *beta, float *c, int *ic, int *jc, int *descc);
FBR_EXPORT void psgemv(const char *trans, int *m, int *n, float *alpha, const float *a, int *ia, int *ja, int *desca, const float *x, int *ix, int *jx, int *descx, int *incx, float *beta, float *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void psger(int *m, int *n, float *alpha, const float *x, int *ix, int *jx, int *descx, int *incx, const float *y, int *iy, int *jy, int *descy, int *incy, float *a, int *ia, int *ja, int *desca);
FBR_EXPORT void psgerfs(const char *trans, int *n, int *nrhs, const float *a, int *ia, int *ja, int *desca, const float *af, int *iaf, int *jaf, int *descaf, int *ipiv, const float *b, int *ib, int *jb, int *descb, float *x, int *ix, int *jx, int *descx, float *ferr, float *berr, float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void psgesv(int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, int *ipiv, float *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void psgesvd(const char *jobu, const char *jobvt, int *m, int *n, float *a, int *ia, int *ja, int *desca, float *s, float *u, int *iu, int *ju, int *descu, float *vt, int *ivt, int *jvt, int *descvt, float *work, int *lwork, int *info);
FBR_EXPORT void psgetrf(int *m, int *n, float *a, int *ia, int *ja, int *desca, int *ipiv, int *info);
FBR_EXPORT void psgetri(int *n, float *a, int *ia, int *ja, int *desca, int *ipiv, float *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void psgetrs(const char *trans, int *n, int *nrhs, const float *a, int *ia, int *ja, int *desca, int *ipiv, float *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void psnrm2(int *n, float *norm, const float *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void psorgqr(int *m, int *n, int *k, float *a, int *ia, int *ja, int *desca, const float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void psposv(const char *uplo, int *n, int *nrhs, float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pspotrf(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *info);
FBR_EXPORT void pspotrs(const char *uplo, int *n, int *nrhs, const float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void psscal(int *n, float *alpha, float *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void psswap(int *n, float *x, int *ix, int *jx, int *descx, int *incx, float *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pssyev(const char *jobz, const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *w, float *z, int *iz, int *jz, int *descz, float *work, int *lwork, int *info);
FBR_EXPORT void pssymm(const char *side, const char *uplo, int *m, int *n, float *alpha, const float *a, int *ia, int *ja, int *desca, const float *b, int *ib, int *jb, int *descb, float *beta, float *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pssymv(const char *uplo, int *n, float *alpha, const float *a, int *ia, int *ja, int *desca, const float *x, int *ix, int *jx, int *descx, int *incx, float *beta, float *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pssyr(const char *uplo, int *n, float *alpha, const float *x, int *ix, int *jx, int *descx, int *incx, float *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pssyr2(const char *uplo, int *n, float *alpha, const float *x, int *ix, int *jx, int *descx, int *incx, const float *y, int *iy, int *jy, int *descy, int *incy, float *a, int *ia, int *ja, int *desca);
FBR_EXPORT void pssyr2k(const char *uplo, const char *trans, int *n, int *k, float *alpha, const float *a, int *ia, int *ja, int *desca, const float *b, int *ib, int *jb, int *descb, float *beta, float *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pssyrk(const char *uplo, const char *trans, int *n, int *k, float *alpha, const float *a, int *ia, int *ja, int *desca, float *beta, float *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pssytrd(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, float *d, float *e, float *tau, float *work, int *lwork, int *info);
FBR_EXPORT void pstrmm(const char *side, const char *uplo, const char *trans, const char *diag, int *m, int *n, float *alpha, const float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb);
FBR_EXPORT void pstrmv(const char *uplo, const char *trans, const char *diag, int *n, const float *a, int *ia, int *ja, int *desca, float *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pstrsm(const char *side, const char *uplo, const char *trans, const char *diag, int *m, int *n, float *alpha, const float *a, int *ia, int *ja, int *desca, float *b, int *ib, int *jb, int *descb);
FBR_EXPORT void pstrsv(const char *uplo, const char *trans, const char *diag, int *n, const float *a, int *ia, int *ja, int *desca, float *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pzamax(int *n, double *amax, int *indx, const double _Complex *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pzasum(int *n, double *asum, const double _Complex *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pzaxpy(int *n, double _Complex *alpha, const double _Complex *x, int *ix, int *jx, int *descx, int *incx, double _Complex *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pzcopy(int *n, const double _Complex *x, int *ix, int *jx, int *descx, int *incx, double _Complex *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pzgecon(const char *norm, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *anorm, double *rcond, double _Complex *work, int *lwork, double *rwork, int *info);
FBR_EXPORT void pzgeequ(int *m, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double *r, double *c, double *rowcnd, double *colcnd, double *amax, int *info);
FBR_EXPORT void pzgels(const char *trans, int *m, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pzgemm(const char *transa, const char *transb, int *m, int *n, int *k, double _Complex *alpha, const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *b, int *ib, int *jb, int *descb, double _Complex *beta, double _Complex *c, int *ic, int *jc, int *descc);
FBR_EXPORT void pzgemv(const char *trans, int *m, int *n, double _Complex *alpha, const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *x, int *ix, int *jx, int *descx, int *incx, double _Complex *beta, double _Complex *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pzgerfs(const char *trans, int *n, int *nrhs, const double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *af, int *iaf, int *jaf, int *descaf, int *ipiv, const double _Complex *b, int *ib, int *jb, int *descb, double _Complex *x, int *ix, int *jx, int *descx, double *ferr, double *berr, double _Complex *work, int *lwork, double *rwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pzgesv(int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pzgesvd(const char *jobu, const char *jobvt, int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *s, double _Complex *u, int *iu, int *ju, int *descu, double _Complex *vt, int *ivt, int *jvt, int *descvt, double _Complex *work, int *lwork, double *rwork, int *info);
FBR_EXPORT void pzgetrf(int *m, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, int *info);
FBR_EXPORT void pzgetri(int *n, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *work, int *lwork, int *iwork, int *liwork, int *info);
FBR_EXPORT void pzgetrs(const char *trans, int *n, int *nrhs, const double _Complex *a, int *ia, int *ja, int *desca, int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pzheev(const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *w, double _Complex *z, int *iz, int *jz, int *descz, double _Complex *work, int *lwork, double *rwork, int *lrwork, int *info);
FBR_EXPORT void pzhetrd(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, double *d, double *e, double _Complex *tau, double _Complex *work, int *lwork, int *info);
FBR_EXPORT void pznrm2(int *n, double *norm, const double _Complex *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pzposv(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pzpotrf(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info);
FBR_EXPORT void pzpotrs(const char *uplo, int *n, int *nrhs, const double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb, int *info);
FBR_EXPORT void pzscal(int *n, double _Complex *alpha, double _Complex *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pzswap(int *n, double _Complex *x, int *ix, int *jx, int *descx, int *incx, double _Complex *y, int *iy, int *jy, int *descy, int *incy);
FBR_EXPORT void pztrmm(const char *side, const char *uplo, const char *trans, const char *diag, int *m, int *n, double _Complex *alpha, const double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb);
FBR_EXPORT void pztrmv(const char *uplo, const char *trans, const char *diag, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double _Complex *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pztrsm(const char *side, const char *uplo, const char *trans, const char *diag, int *m, int *n, double _Complex *alpha, const double _Complex *a, int *ia, int *ja, int *desca, double _Complex *b, int *ib, int *jb, int *descb);
FBR_EXPORT void pztrsv(const char *uplo, const char *trans, const char *diag, int *n, const double _Complex *a, int *ia, int *ja, int *desca, double _Complex *x, int *ix, int *jx, int *descx, int *incx);
FBR_EXPORT void pzungqr(int *m, int *n, int *k, double _Complex *a, int *ia, int *ja, int *desca, const double _Complex *tau, double _Complex *work, int *lwork, int *info);
/* end Auto-generated no-underscore ScaLAPACK C aliases */

#endif
