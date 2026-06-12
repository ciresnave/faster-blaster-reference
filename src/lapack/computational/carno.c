/* carno - Complex single-precision Arnoldi iteration skeleton. */
#include <blas_reference.h>

#include "../../../include/blas_attributes.h"

LAPACK_KERNEL FBR_EXPORT void carno_(int *m, int *n, int *k, float _Complex *a, int *lda, float _Complex *v, int *ldv,
                                     float _Complex *h, int *ldh, float _Complex *work, int *info) {
    int mm;
    int kk;
    int ldv_val;
    int ldh_val;

    (void)a;
    (void)lda;
    (void)work;

    if (*m <= 0 || *n <= 0) {
        *info = -1;
        return;
    }
    *info = 0;

    mm = *m;
    kk = *k;
    ldv_val = *ldv;
    ldh_val = *ldh;

    if (kk <= 0 || kk > mm) {
        *info = -1;
        return;
    }

    for (int j = 0; j < kk; j++) {
        for (int i = 0; i < mm; i++) {
            v[i + (j * ldv_val)] = (i == j) ? 1.0F : 0.0F;
        }
    }

    for (int j = 0; j < kk; j++) {
        for (int i = 0; i < kk; i++) {
            h[i + (j * ldh_val)] = 0.0F;
        }
    }
}
