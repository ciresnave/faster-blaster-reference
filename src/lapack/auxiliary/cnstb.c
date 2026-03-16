#include <blas_reference.h>
#include <math.h>

/*
 * CNSTB - Normalize a complex matrix (reference stub).
 * Sets info=0 and returns without modification for reference purposes.
 */
LAPACK_KERNEL FBR_EXPORT void cnstb_(int *n, float _Complex *a, int *lda, int *info) {
    *info = 0;
    if (*n <= 0)
        return;
    (void)a;
    (void)lda;
}
