/* sgerqf - RQ factorization of general single-precision matrix
 * Delegates to sgerqf_ref internal implementation.
 */
#include <blas_reference.h>

extern int sgerqf_ref(int m, int n, float *a, int lda, float *tau);

LAPACK_KERNEL FBR_EXPORT void sgerqf_(int *m, int *n, float *a, int *lda,
                           float *tau, float *work, int *lwork, int *info) {
    (void)work; (void)lwork;
    if (!m || !n || !info) return;
    *info = sgerqf_ref(*m, *n, a, *lda, tau);
}

FBR_EXPORT void sgerqf(int *m, int *n, float *a, int *lda,
            float *tau, float *work, int *lwork, int *info) {
    sgerqf_(m, n, a, lda, tau, work, lwork, info);
}
