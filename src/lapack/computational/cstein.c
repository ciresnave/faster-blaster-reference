#include <blas_reference.h>

#include <stddef.h>
#include <stdlib.h>

extern void sstein_(const int *n, const float *d, const float *e, const int *m, float *w, const int *iblock,
                    const int *isplit, float *z, const int *ldz, float *work, int *iwork, int *ifail, int *info);

LAPACK_KERNEL FBR_EXPORT void cstein_(int *n, const float *d, const float *e, int *m, const float *w, const int *iblock,
                                      const int *isplit, float _Complex *z, int *ldz, float *work, int *iwork,
                                      int *ifail, int *info) {
    const int n_val = (n != NULL) ? *n : -1;
    const int m_val = (m != NULL) ? *m : -1;
    const int ldz_val = (ldz != NULL) ? *ldz : 0;
    float *w_copy = NULL;
    float *z_real = NULL;

    if (info == NULL) {
        return;
    }
    *info = 0;

    if (n_val < 0) {
        *info = -1;
        return;
    }
    if (m_val < 0 || m_val > n_val) {
        *info = -4;
        return;
    }
    if (ldz_val < ((n_val > 0) ? n_val : 1)) {
        *info = -9;
        return;
    }
    if (m_val == 0 || n_val == 0) {
        return;
    }
    if (d == NULL || w == NULL || iblock == NULL || isplit == NULL || z == NULL || ifail == NULL) {
        *info = 1;
        return;
    }
    if (n_val > 1 && e == NULL) {
        *info = 1;
        return;
    }

    w_copy = (float *)malloc((size_t)m_val * sizeof(float));
    z_real = (float *)malloc((size_t)ldz_val * (size_t)m_val * sizeof(float));
    if (w_copy == NULL || z_real == NULL) {
        free(w_copy);
        free(z_real);
        *info = 1;
        return;
    }

    for (int col = 0; col < m_val; col++) {
        w_copy[col] = w[col];
        for (int row = 0; row < ldz_val; row++) {
            z_real[row + ((ptrdiff_t)col * ldz_val)] = 0.0F;
            z[row + ((ptrdiff_t)col * ldz_val)] = 0.0F;
        }
    }

    sstein_(n, d, e, m, w_copy, iblock, isplit, z_real, ldz, work, iwork, ifail, info);

    for (int col = 0; col < m_val; col++) {
        for (int row = 0; row < n_val; row++) {
            z[row + ((ptrdiff_t)col * ldz_val)] = z_real[row + ((ptrdiff_t)col * ldz_val)];
        }
    }

    free(w_copy);
    free(z_real);
}
