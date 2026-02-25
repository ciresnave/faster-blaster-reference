/* dtbsv_.c — Fortran ABI wrapper for dtbsv_ref (double-precision TBSV)
 *
 * Standard BLAS DTBSV: solve op(A)*x = b where A is a triangular banded matrix.
 */

#include <blas_reference.h>

void dtbsv_(const char *uplo, const char *trans, const char *diag,
            const int *n, const int *k, const double *a, const int *lda,
            double *x, const int *incx) {
    dtbsv_ref(*uplo, *trans, *diag, *n, *k, a, *lda, x, *incx);
}

