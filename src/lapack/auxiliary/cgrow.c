/* cgrow - Compute row growth factor (stub) */
#include <blas_reference.h>
#include <stddef.h>
#include <math.h>

LAPACK_AUX void cgrow_(int *n, float *a, int *lda, float *af, int *ldaf, float *rowgrow) {
    (void)n; (void)a; (void)lda; (void)af; (void)ldaf;
    if (rowgrow != NULL) *rowgrow = 1.0f;
}
