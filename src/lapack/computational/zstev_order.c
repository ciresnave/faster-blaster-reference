#include <blas_reference.h>

#include <stddef.h>

static char fb_zstev_order_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - 'a' + 'A');
    }
    return value;
}

static void fb_zstev_order_sort(int n, double *d, double _Complex *z, int ldz, int want_vectors) {
    for (int i = 0; i < n - 1; ++i) {
        for (int j = 0; j < n - i - 1; ++j) {
            if (d[j] > d[j + 1]) {
                const double tmp = d[j];
                d[j] = d[j + 1];
                d[j + 1] = tmp;

                if (want_vectors) {
                    for (int row = 0; row < n; ++row) {
                        const ptrdiff_t left = row + ((ptrdiff_t)j * ldz);
                        const ptrdiff_t right = row + ((ptrdiff_t)(j + 1) * ldz);
                        const double _Complex tmp_vec = z[left];
                        z[left] = z[right];
                        z[right] = tmp_vec;
                    }
                }
            }
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void zstev_order_(char *jobz, int *n, double *d, double *e, double _Complex *z, int *ldz,
                                           double *work, int *info) {
    const int n_val = (n != NULL) ? *n : -1;
    const char jobz_val = fb_zstev_order_upper((jobz != NULL) ? jobz[0] : (char)0);
    const int want_vectors = (jobz_val == 'V');
    int ldz_val = 1;
    char compz = 'N';

    if (info == NULL) {
        return;
    }
    *info = 0;

    if (jobz_val != 'N' && jobz_val != 'V') {
        *info = -1;
        return;
    }
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (ldz == NULL) {
        *info = -6;
        return;
    }

    ldz_val = *ldz;
    if (ldz_val < 1 || (want_vectors && ldz_val < ((n_val > 0) ? n_val : 1))) {
        *info = -6;
        return;
    }
    if (n_val == 0) {
        return;
    }
    if (d == NULL || (n_val > 1 && e == NULL) || (want_vectors && z == NULL)) {
        *info = 1;
        return;
    }

    compz = want_vectors ? 'I' : 'N';
    zsteqr_(&compz, n, d, e, z, &ldz_val, work, info);
    if (*info != 0) {
        return;
    }

    fb_zstev_order_sort(n_val, d, z, ldz_val, want_vectors);
}
