#include <blas_reference.h>

#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>

static char fb_zsteqr_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - 'a' + 'A');
    }
    return value;
}

LAPACK_KERNEL FBR_EXPORT void zsteqr_(char *compz, int *n, double *d, double *e, double _Complex *z, int *ldz,
                                      double *work, int *info) {
    const int n_val = (n != NULL) ? *n : -1;
    const int compz_raw = (compz != NULL) ? (unsigned char)compz[0] : 0;
    const char compz_val = fb_zsteqr_upper((char)compz_raw);
    const int want_vectors = (compz_val == 'I' || compz_val == 'V');
    int ldz_val = 1;

    if (info == NULL) {
        return;
    }
    *info = 0;

    if (compz_val != 'N' && compz_val != 'V' && compz_val != 'I') {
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
    if (d == NULL) {
        *info = 1;
        return;
    }
    if (n_val > 1 && e == NULL) {
        *info = 1;
        return;
    }
    if (want_vectors && z == NULL) {
        *info = 1;
        return;
    }

    if (compz_val == 'N') {
        char compz_real = 'N';
        double dummy_z = 0.0;
        int dummy_ldz = 1;

        dsteqr_(&compz_real, n, d, e, &dummy_z, &dummy_ldz, work, info);
        return;
    }

    if (n_val == 1) {
        if (compz_val == 'I') {
            z[0] = 1.0;
        }
        return;
    }

    {
        char compz_real = 'I';
        int q_ldz = n_val;
        double *q_real = (double *)malloc((size_t)n_val * (size_t)n_val * sizeof(double));
        double _Complex *z_input = NULL;

        if (q_real == NULL) {
            *info = 1;
            return;
        }

        if (compz_val == 'V') {
            z_input = (double _Complex *)malloc((size_t)ldz_val * (size_t)n_val * sizeof(double _Complex));
            if (z_input == NULL) {
                free(q_real);
                *info = 1;
                return;
            }

            for (int col = 0; col < n_val; col++) {
                for (int row = 0; row < n_val; row++) {
                    z_input[row + ((ptrdiff_t)col * ldz_val)] = z[row + ((ptrdiff_t)col * ldz_val)];
                }
            }
        }

        dsteqr_(&compz_real, n, d, e, q_real, &q_ldz, work, info);

        if (compz_val == 'I') {
            for (int col = 0; col < n_val; col++) {
                for (int row = 0; row < n_val; row++) {
                    z[row + ((ptrdiff_t)col * ldz_val)] = q_real[row + ((ptrdiff_t)col * q_ldz)];
                }
            }
        } else {
            for (int col = 0; col < n_val; col++) {
                for (int row = 0; row < n_val; row++) {
                    double _Complex accum = 0.0;
                    for (int k = 0; k < n_val; k++) {
                        accum += z_input[row + ((ptrdiff_t)k * ldz_val)] * q_real[k + ((ptrdiff_t)col * q_ldz)];
                    }
                    z[row + ((ptrdiff_t)col * ldz_val)] = accum;
                }
            }
        }

        free(q_real);
        free(z_input);
    }
}
