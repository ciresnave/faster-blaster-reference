#include <blas_reference.h>

#include <stddef.h>
#include <stdlib.h>

extern void dstein_(const int *n, const double *d, const double *e, const int *m, double *w, const int *iblock,
                    const int *isplit, double *z, const int *ldz, double *work, int *iwork, int *ifail, int *info);

LAPACK_KERNEL FBR_EXPORT void zstein_(int *n, const double *d, const double *e, int *m, const double *w,
                                      const int *iblock, const int *isplit, double _Complex *z, int *ldz, double *work,
                                      int *iwork, int *ifail, int *info) {
    const int n_val = (n != NULL) ? *n : -1;
    const int m_val = (m != NULL) ? *m : -1;
    const int ldz_val = (ldz != NULL) ? *ldz : 0;
    double *w_copy = NULL;
    double *z_real = NULL;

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

    w_copy = (double *)malloc((size_t)m_val * sizeof(double));
    z_real = (double *)malloc((size_t)ldz_val * (size_t)m_val * sizeof(double));
    if (w_copy == NULL || z_real == NULL) {
        free(w_copy);
        free(z_real);
        *info = 1;
        return;
    }

    for (int col = 0; col < m_val; col++) {
        w_copy[col] = w[col];
        for (int row = 0; row < ldz_val; row++) {
            z_real[row + ((ptrdiff_t)col * ldz_val)] = 0.0;
            z[row + ((ptrdiff_t)col * ldz_val)] = 0.0;
        }
    }

    dstein_(n, d, e, m, w_copy, iblock, isplit, z_real, ldz, work, iwork, ifail, info);

    for (int col = 0; col < m_val; col++) {
        for (int row = 0; row < n_val; row++) {
            z[row + ((ptrdiff_t)col * ldz_val)] = z_real[row + ((ptrdiff_t)col * ldz_val)];
        }
    }

    free(w_copy);
    free(z_real);
}
