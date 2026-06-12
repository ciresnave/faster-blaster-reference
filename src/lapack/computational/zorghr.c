/* ZORGHR - compatibility alias to ZUNGHR. */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zorghr_(int *n, int *ilo, int *ihi, double _Complex *a, int *lda,
                                      const double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    zunghr_(n, ilo, ihi, a, lda, tau, work, lwork, info);
}
