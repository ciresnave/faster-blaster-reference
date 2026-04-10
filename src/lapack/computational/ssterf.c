/* QR no eigenvectors */
#include <stddef.h>
#include <stdint.h>


#include <blas_reference.h>

#include <float.h>
#include <math.h>
#include <stdlib.h>

static int fb_jacobi_tridiag_eig_float(int n, const float *diag, const float *offdiag, float *eigs) {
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

    for (int sweep = 0; sweep < max_sweeps; sweep++) {
        float off_sum = 0.0F;
        float max_diag = 0.0F;

        for (int q = 0; q < n; q++) {
            float aqq = fabsf(matrix[(size_t)q + ((size_t)q * stride)]);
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
                float apq = matrix[(size_t)p + ((size_t)q * stride)];
                float app = matrix[(size_t)p + ((size_t)p * stride)];
                float aqq = matrix[(size_t)q + ((size_t)q * stride)];
                float scale = fabsf(app) + fabsf(aqq) + 1.0F;

                if (fabsf(apq) <= 8.0F * eps * scale) {
                    continue;
                }

                float tau = (aqq - app) / (2.0F * apq);
                float t = (tau >= 0.0F) ? 1.0F / (tau + sqrtf(1.0F + (tau * tau)))
                                        : -1.0F / (-tau + sqrtf(1.0F + (tau * tau)));
                float c = 1.0F / sqrtf(1.0F + (t * t));
                float s = t * c;

                for (int r = 0; r < n; r++) {
                    if (r == p || r == q) {
                        continue;
                    }

                    float arp = matrix[(size_t)r + ((size_t)p * stride)];
                    float arq = matrix[(size_t)r + ((size_t)q * stride)];
                    float new_rp = (c * arp) - (s * arq);
                    float new_rq = (s * arp) + (c * arq);

                    matrix[(size_t)r + ((size_t)p * stride)] = new_rp;
                    matrix[(size_t)p + ((size_t)r * stride)] = new_rp;
                    matrix[(size_t)r + ((size_t)q * stride)] = new_rq;
                    matrix[(size_t)q + ((size_t)r * stride)] = new_rq;
                }

                matrix[(size_t)p + ((size_t)p * stride)] = app - (t * apq);
                matrix[(size_t)q + ((size_t)q * stride)] = aqq + (t * apq);
                matrix[(size_t)p + ((size_t)q * stride)] = 0.0F;
                matrix[(size_t)q + ((size_t)p * stride)] = 0.0F;
            }
        }
    }

    for (int i = 0; i < n; i++) {
        eigs[i] = matrix[(size_t)i + ((size_t)i * stride)];
    }

    free(matrix);

    if (!converged) {
        return 1;
    }

    for (int i = 0; i < n - 1; i++) {
        int min_index = i;

        for (int j = i + 1; j < n; j++) {
            if (eigs[j] < eigs[min_index]) {
                min_index = j;
            }
        }

        if (min_index != i) {
            float tmp = eigs[i];
            eigs[i] = eigs[min_index];
            eigs[min_index] = tmp;
        }
    }

    return 0;
}

/* SSTERF - Compute all eigenvalues of tridiagonal matrix via a dense symmetric
   Jacobi solve. This reference path prioritizes correctness over performance. */
LAPACK_KERNEL FBR_EXPORT void ssterf_(const int *n, float *d, float *e, int *info) {
    const int n_val = *n;

    *info = 0;

    if (n_val < 0) {
        *info = -1;
        return;
    }
    if (n_val == 0) {
        return;
    }
    if (d == NULL) {
        *info = -2;
        return;
    }
    if (n_val > 1 && e == NULL) {
        *info = -3;
        return;
    }
    if (n_val == 1) {
        return;
    }

    if (fb_jacobi_tridiag_eig_float(n_val, d, e, d) != 0) {
        *info = 1;
        return;
    }

    for (int i = 0; i < n_val - 1; i++) {
        e[i] = 0.0F;
    }
}

