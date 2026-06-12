/* CORGHR - compatibility alias to CUNGHR. */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void corghr_(int *n, int *ilo, int *ihi, float _Complex *a, int *lda,
                                      const float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    cunghr_(n, ilo, ihi, a, lda, tau, work, lwork, info);
}
