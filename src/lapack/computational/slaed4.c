/* slaed4 - Solve secular equation */
#include <blas_reference.h>

#include <math.h>
#include <stdlib.h>

static void fb_slaed4_swap_columns(float *matrix, int rows, int left, int right) {
    for (int row = 0; row < rows; ++row) {
        float tmp = matrix[row + (left * rows)];
        matrix[row + (left * rows)] = matrix[row + (right * rows)];
        matrix[row + (right * rows)] = tmp;
    }
}

static void fb_slaed4_jacobi(int n, float *matrix, float *eigenvalues, float *eigenvectors) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            eigenvectors[row + (col * n)] = (row == col) ? 1.0F : 0.0F;
        }
    }

    for (int sweep = 0; sweep < 64; ++sweep) {
        float max_offdiag = 0.0F;
        int p = 0;
        int q = 0;

        for (int col = 1; col < n; ++col) {
            for (int row = 0; row < col; ++row) {
                float value = fabsf(matrix[row + (col * n)]);
                if (value > max_offdiag) {
                    max_offdiag = value;
                    p = row;
                    q = col;
                }
            }
        }

        if (max_offdiag <= 1.0e-6F) {
            break;
        }

        float app = matrix[p + (p * n)];
        float aqq = matrix[q + (q * n)];
        float apq = matrix[p + (q * n)];
        float tau = (aqq - app) / (2.0F * apq);
        float t =
            (tau >= 0.0F) ? (1.0F / (tau + sqrtf(1.0F + (tau * tau)))) : (-1.0F / (-tau + sqrtf(1.0F + (tau * tau))));
        float c = 1.0F / sqrtf(1.0F + (t * t));
        float s = t * c;

        matrix[p + (p * n)] = app - (t * apq);
        matrix[q + (q * n)] = aqq + (t * apq);
        matrix[p + (q * n)] = 0.0F;
        matrix[q + (p * n)] = 0.0F;

        for (int col = 0; col < n; ++col) {
            if (col == p || col == q) {
                continue;
            }
            float mp = matrix[p + (col * n)];
            float mq = matrix[q + (col * n)];
            matrix[p + (col * n)] = (c * mp) - (s * mq);
            matrix[col + (p * n)] = matrix[p + (col * n)];
            matrix[q + (col * n)] = (s * mp) + (c * mq);
            matrix[col + (q * n)] = matrix[q + (col * n)];
        }

        for (int row = 0; row < n; ++row) {
            float vp = eigenvectors[row + (p * n)];
            float vq = eigenvectors[row + (q * n)];
            eigenvectors[row + (p * n)] = (c * vp) - (s * vq);
            eigenvectors[row + (q * n)] = (s * vp) + (c * vq);
        }
    }

    for (int idx = 0; idx < n; ++idx) {
        eigenvalues[idx] = matrix[idx + (idx * n)];
    }

    for (int i = 0; i < n - 1; ++i) {
        int min_index = i;
        for (int j = i + 1; j < n; ++j) {
            if (eigenvalues[j] < eigenvalues[min_index]) {
                min_index = j;
            }
        }
        if (min_index != i) {
            float tmp = eigenvalues[i];
            eigenvalues[i] = eigenvalues[min_index];
            eigenvalues[min_index] = tmp;
            fb_slaed4_swap_columns(eigenvectors, n, i, min_index);
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void slaed4_(int *n, int *i, float *d, float *z, float *delta, float *rho, float *dlam,
                                      int *info) {
    const int n_value = *n;
    const int i_value = *i;
    float *dense = NULL;
    float *eigenvalues = NULL;
    float *eigenvectors = NULL;

    *info = 0;
    if (n_value < 1) {
        *info = -1;
        return;
    }
    if (i_value < 1 || i_value > n_value) {
        *info = -2;
        return;
    }
    if (n_value == 1) {
        *dlam = d[0] + ((*rho) * z[0] * z[0]);
        delta[0] = 1.0F;
        return;
    }

    dense = (float *)malloc(sizeof(float) * (size_t)n_value * (size_t)n_value);
    eigenvalues = (float *)malloc(sizeof(float) * (size_t)n_value);
    eigenvectors = (float *)malloc(sizeof(float) * (size_t)n_value * (size_t)n_value);
    if (dense == NULL || eigenvalues == NULL || eigenvectors == NULL) {
        free(dense);
        free(eigenvalues);
        free(eigenvectors);
        *info = 1;
        return;
    }

    for (int col = 0; col < n_value; ++col) {
        for (int row = 0; row < n_value; ++row) {
            float value = (*rho) * z[row] * z[col];
            if (row == col) {
                value += d[row];
            }
            dense[row + (col * n_value)] = value;
        }
    }

    fb_slaed4_jacobi(n_value, dense, eigenvalues, eigenvectors);
    *dlam = eigenvalues[i_value - 1];
    for (int j = 0; j < n_value; ++j) {
        delta[j] = d[j] - *dlam;
    }

    free(dense);
    free(eigenvalues);
    free(eigenvectors);
}
