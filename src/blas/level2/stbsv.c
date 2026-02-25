/* stbsv_.c — Fortran ABI wrapper for stbsv_ref (single-precision TBSV)
 *
 * Standard BLAS STBSV: solve op(A)*x = b where A is a triangular banded matrix.
 * Fortran calling convention: all scalars passed by pointer, trailing underscore.
 */

#include <blas_reference.h>

void stbsv_(const char *uplo, const char *trans, const char *diag,
            const int *n, const int *k, const float *a, const int *lda,
            float *x, const int *incx) {
    stbsv_ref(*uplo, *trans, *diag, *n, *k, a, *lda, x, *incx);
}

