#include <blas_reference.h>

#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdlib.h>

static char fb_spteqr_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - 'a' + 'A');
    }
    return value;
}

static int fb_spteqr_check_positive_definite(int n, const float *d, const float *e) {
    float pivot = 0.0F;

    if (n <= 0) {
        return 0;
    }

    pivot = d[0];
    if (pivot <= 0.0F) {
        return 1;
    }

    for (int i = 0; i < n - 1; i++) {
        const float next_pivot = d[i + 1] - ((e[i] * e[i]) / pivot);

        if (next_pivot <= 0.0F) {
            return i + 2;
        }

        pivot = next_pivot;
    }

    return 0;
}

static void fb_spteqr_set_identity(int n, float *z, int ldz) {
    for (int col = 0; col < n; col++) {
        for (int row = 0; row < n; row++) {
            z[row + ((ptrdiff_t)col * ldz)] = (row == col) ? 1.0F : 0.0F;
        }
    }
}

static void fb_spteqr_sort_descending(int n, float *d, float *z, int ldz, int want_vectors) {
    for (int i = 0; i < n - 1; i++) {
        int max_index = i;

        for (int j = i + 1; j < n; j++) {
            if (d[j] > d[max_index]) {
                max_index = j;
            }
        }

        if (max_index != i) {
            const float d_tmp = d[i];
            d[i] = d[max_index];
            d[max_index] = d_tmp;

            if (want_vectors) {
                for (int row = 0; row < n; row++) {
                    const ptrdiff_t left = row + ((ptrdiff_t)i * ldz);
                    const ptrdiff_t right = row + ((ptrdiff_t)max_index * ldz);
                    const float z_tmp = z[left];
                    z[left] = z[right];
                    z[right] = z_tmp;
                }
            }
        }
    }
}

static int fb_spteqr_jacobi_eigensystem(int n, const float *diag, const float *offdiag, float *eigvals,
                                        float *eigvecs) {
    const int max_sweeps = 128;
    const float eps = FLT_EPSILON;
    const size_t stride = (size_t)n;
    float *matrix = (float *)calloc((size_t)n * (size_t)n, sizeof(float));
    int converged = 0;

    if (matrix == NULL) {
        return -1;
    }

    for (int i = 0; i < n; i++) {
        matrix[(size_t)i + ((size_t)i * stride)] = diag[i];
        if (i + 1 < n) {
            matrix[(size_t)i + ((size_t)(i + 1) * stride)] = offdiag[i];
            matrix[(size_t)(i + 1) + ((size_t)i * stride)] = offdiag[i];
        }
    }

    if (eigvecs != NULL) {
        fb_spteqr_set_identity(n, eigvecs, n);
    }

    for (int sweep = 0; sweep < max_sweeps; sweep++) {
        float off_sum = 0.0F;
        float max_diag = 0.0F;

        for (int q = 0; q < n; q++) {
            const float aqq = fabsf(matrix[(size_t)q + ((size_t)q * stride)]);
            if (aqq > max_diag) {
                max_diag = aqq;
            }
            for (int p = 0; p < q; p++) {
                off_sum += fabsf(matrix[(size_t)p + ((size_t)q * stride)]);
            }
        }

        if (off_sum <= 64.0F * eps * ((max_diag > 1.0F) ? max_diag : 1.0F)) {
            converged = 1;
            break;
        }

        for (int p = 0; p < n - 1; p++) {
            for (int q = p + 1; q < n; q++) {
                const float apq = matrix[(size_t)p + ((size_t)q * stride)];
                const float app = matrix[(size_t)p + ((size_t)p * stride)];
                const float aqq = matrix[(size_t)q + ((size_t)q * stride)];
                const float scale = fabsf(app) + fabsf(aqq) + 1.0F;

                if (fabsf(apq) <= 8.0F * eps * scale) {
                    continue;
                }

                const float tau = (aqq - app) / (2.0F * apq);
                const float t = (tau >= 0.0F) ? 1.0F / (tau + sqrtf(1.0F + (tau * tau)))
                                              : -1.0F / (-tau + sqrtf(1.0F + (tau * tau)));
                const float c = 1.0F / sqrtf(1.0F + (t * t));
                const float s = t * c;

                for (int r = 0; r < n; r++) {
                    if (r == p || r == q) {
                        continue;
                    }

                    const float arp = matrix[(size_t)r + ((size_t)p * stride)];
                    const float arq = matrix[(size_t)r + ((size_t)q * stride)];
                    const float new_rp = (c * arp) - (s * arq);
                    const float new_rq = (s * arp) + (c * arq);

                    matrix[(size_t)r + ((size_t)p * stride)] = new_rp;
                    matrix[(size_t)p + ((size_t)r * stride)] = new_rp;
                    matrix[(size_t)r + ((size_t)q * stride)] = new_rq;
                    matrix[(size_t)q + ((size_t)r * stride)] = new_rq;
                }

                matrix[(size_t)p + ((size_t)p * stride)] = app - (t * apq);
                matrix[(size_t)q + ((size_t)q * stride)] = aqq + (t * apq);
                matrix[(size_t)p + ((size_t)q * stride)] = 0.0F;
                matrix[(size_t)q + ((size_t)p * stride)] = 0.0F;

                if (eigvecs != NULL) {
                    for (int row = 0; row < n; row++) {
                        const ptrdiff_t left = row + ((ptrdiff_t)p * n);
                        const ptrdiff_t right = row + ((ptrdiff_t)q * n);
                        const float vp = eigvecs[left];
                        const float vq = eigvecs[right];

                        eigvecs[left] = (c * vp) - (s * vq);
                        eigvecs[right] = (s * vp) + (c * vq);
                    }
                }
            }
        }
    }

    for (int i = 0; i < n; i++) {
        eigvals[i] = matrix[(size_t)i + ((size_t)i * stride)];
    }

    free(matrix);

    if (!converged) {
        return 1;
    }

    fb_spteqr_sort_descending(n, eigvals, eigvecs, n, eigvecs != NULL);
    return 0;
}

/* SPTEQR - Compute eigenvalues/eigenvectors of a positive definite tridiagonal matrix. */
LAPACK_KERNEL FBR_EXPORT void spteqr_(char *compz, int *n, float *d, float *e, float *z, int *ldz, float *work,
                                      int *info) {
    char compz_raw = 0;
    const int n_val = (n != NULL) ? *n : -1;
    char compz_val = 0;
    int want_vectors = 0;
    int ldz_val = 1;
    float *tridiag_vectors = NULL;
    float *z_input = NULL;

    (void)work;

    if (info == NULL) {
        return;
    }
    *info = 0;

    if (compz != NULL) {
        compz_raw = compz[0];
    }
    compz_val = fb_spteqr_upper(compz_raw);
    want_vectors = (compz_val == 'I' || compz_val == 'V');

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
    if (ldz_val < 1 || (want_vectors && ldz_val < ((n_val > 1) ? n_val : 1))) {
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

    if (compz_val == 'I') {
        fb_spteqr_set_identity(n_val, z, ldz_val);
    }

    if (n_val == 1) {
        if (want_vectors) {
            z[0] = 1.0F;
        }
        return;
    }

    *info = fb_spteqr_check_positive_definite(n_val, d, e);
    if (*info != 0) {
        return;
    }

    if (want_vectors) {
        tridiag_vectors = (float *)malloc((size_t)n_val * (size_t)n_val * sizeof(float));
        if (tridiag_vectors == NULL) {
            *info = 1;
            return;
        }

        if (compz_val == 'V') {
            z_input = (float *)malloc((size_t)ldz_val * (size_t)n_val * sizeof(float));
            if (z_input == NULL) {
                free(tridiag_vectors);
                *info = 1;
                return;
            }

            for (int col = 0; col < n_val; col++) {
                for (int row = 0; row < n_val; row++) {
                    z_input[row + ((ptrdiff_t)col * ldz_val)] = z[row + ((ptrdiff_t)col * ldz_val)];
                }
            }
        }
    }

    *info = fb_spteqr_jacobi_eigensystem(n_val, d, e, d, tridiag_vectors);
    if (*info != 0) {
        free(tridiag_vectors);
        free(z_input);
        return;
    }

    for (int i = 0; i < n_val - 1; i++) {
        e[i] = 0.0F;
    }

    if (want_vectors) {
        if (compz_val == 'I') {
            for (int col = 0; col < n_val; col++) {
                for (int row = 0; row < n_val; row++) {
                    z[row + ((ptrdiff_t)col * ldz_val)] = tridiag_vectors[row + ((ptrdiff_t)col * n_val)];
                }
            }
        } else {
            for (int col = 0; col < n_val; col++) {
                for (int row = 0; row < n_val; row++) {
                    float accum = 0.0F;
                    for (int k = 0; k < n_val; k++) {
                        accum +=
                            z_input[row + ((ptrdiff_t)k * ldz_val)] * tridiag_vectors[k + ((ptrdiff_t)col * n_val)];
                    }
                    z[row + ((ptrdiff_t)col * ldz_val)] = accum;
                }
            }
        }
    }

    free(tridiag_vectors);
    free(z_input);
}
