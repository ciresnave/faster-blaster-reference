/* dlaed4 - Solve secular equation */
#include <blas_reference.h>

#include <math.h>
#include <stdlib.h>

static void fb_dlaed4_swap_columns(double *matrix, int rows, int left, int right) {
    for (int row = 0; row < rows; ++row) {
        double tmp = matrix[row + (left * rows)];
        matrix[row + (left * rows)] = matrix[row + (right * rows)];
        matrix[row + (right * rows)] = tmp;
    }
}

static void fb_dlaed4_jacobi(int n, double *matrix, double *eigenvalues, double *eigenvectors) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            eigenvectors[row + (col * n)] = (row == col) ? 1.0 : 0.0;
        }
    }

    for (int sweep = 0; sweep < 64; ++sweep) {
        double max_offdiag = 0.0;
        int p = 0;
        int q = 0;

        for (int col = 1; col < n; ++col) {
            for (int row = 0; row < col; ++row) {
                double value = fabs(matrix[row + (col * n)]);
                if (value > max_offdiag) {
                    max_offdiag = value;
                    p = row;
                    q = col;
                }
            }
        }

        if (max_offdiag <= 1.0e-12) {
            break;
        }

        double app = matrix[p + (p * n)];
        double aqq = matrix[q + (q * n)];
        double apq = matrix[p + (q * n)];
        double tau = (aqq - app) / (2.0 * apq);
        double t = (tau >= 0.0) ? (1.0 / (tau + sqrt(1.0 + (tau * tau)))) : (-1.0 / (-tau + sqrt(1.0 + (tau * tau))));
        double c = 1.0 / sqrt(1.0 + (t * t));
        double s = t * c;

        matrix[p + (p * n)] = app - (t * apq);
        matrix[q + (q * n)] = aqq + (t * apq);
        matrix[p + (q * n)] = 0.0;
        matrix[q + (p * n)] = 0.0;

        for (int col = 0; col < n; ++col) {
            if (col == p || col == q) {
                continue;
            }
            double mp = matrix[p + (col * n)];
            double mq = matrix[q + (col * n)];
            matrix[p + (col * n)] = (c * mp) - (s * mq);
            matrix[col + (p * n)] = matrix[p + (col * n)];
            matrix[q + (col * n)] = (s * mp) + (c * mq);
            matrix[col + (q * n)] = matrix[q + (col * n)];
        }

        for (int row = 0; row < n; ++row) {
            double vp = eigenvectors[row + (p * n)];
            double vq = eigenvectors[row + (q * n)];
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
            double tmp = eigenvalues[i];
            eigenvalues[i] = eigenvalues[min_index];
            eigenvalues[min_index] = tmp;
            fb_dlaed4_swap_columns(eigenvectors, n, i, min_index);
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void dlaed4_(int *n, int *i, double *d, double *z, double *delta, double *rho, double *dlam,
                                      int *info) {
    const int n_value = *n;
    const int i_value = *i;
    double *dense = NULL;
    double *eigenvalues = NULL;
    double *eigenvectors = NULL;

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
        delta[0] = 1.0;
        return;
    }

    dense = (double *)malloc(sizeof(double) * (size_t)n_value * (size_t)n_value);
    eigenvalues = (double *)malloc(sizeof(double) * (size_t)n_value);
    eigenvectors = (double *)malloc(sizeof(double) * (size_t)n_value * (size_t)n_value);
    if (dense == NULL || eigenvalues == NULL || eigenvectors == NULL) {
        free(dense);
        free(eigenvalues);
        free(eigenvectors);
        *info = 1;
        return;
    }

    for (int col = 0; col < n_value; ++col) {
        for (int row = 0; row < n_value; ++row) {
            double value = (*rho) * z[row] * z[col];
            if (row == col) {
                value += d[row];
            }
            dense[row + (col * n_value)] = value;
        }
    }

    fb_dlaed4_jacobi(n_value, dense, eigenvalues, eigenvectors);
    *dlam = eigenvalues[i_value - 1];
    for (int j = 0; j < n_value; ++j) {
        delta[j] = d[j] - *dlam;
    }

    free(dense);
    free(eigenvalues);
    free(eigenvectors);
}
