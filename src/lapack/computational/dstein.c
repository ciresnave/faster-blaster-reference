#include <blas_reference.h>

#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdlib.h>

static void fb_dstein_set_identity(int n, double *z, int ldz) {
    for (int col = 0; col < n; col++) {
        for (int row = 0; row < n; row++) {
            z[row + ((ptrdiff_t)col * ldz)] = (row == col) ? 1.0 : 0.0;
        }
    }
}

static void fb_dstein_sort_ascending(int n, double *eigvals, double *eigvecs, int ldz) {
    for (int i = 0; i < n - 1; i++) {
        int min_index = i;

        for (int j = i + 1; j < n; j++) {
            if (eigvals[j] < eigvals[min_index]) {
                min_index = j;
            }
        }

        if (min_index != i) {
            const double value = eigvals[i];
            eigvals[i] = eigvals[min_index];
            eigvals[min_index] = value;

            if (eigvecs != NULL) {
                for (int row = 0; row < n; row++) {
                    const ptrdiff_t left = row + ((ptrdiff_t)i * ldz);
                    const ptrdiff_t right = row + ((ptrdiff_t)min_index * ldz);
                    const double tmp = eigvecs[left];
                    eigvecs[left] = eigvecs[right];
                    eigvecs[right] = tmp;
                }
            }
        }
    }
}

static int fb_dstein_jacobi_eigensystem(int n, const double *diag, const double *offdiag, double *eigvals,
                                        double *eigvecs) {
    const int max_sweeps = 128;
    const double eps = DBL_EPSILON;
    const size_t stride = (size_t)n;
    double *matrix = (double *)calloc((size_t)n * (size_t)n, sizeof(double));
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
        fb_dstein_set_identity(n, eigvecs, n);
    }

    for (int sweep = 0; sweep < max_sweeps; sweep++) {
        double off_sum = 0.0;
        double max_diag = 0.0;

        for (int q = 0; q < n; q++) {
            const double aqq = fabs(matrix[(size_t)q + ((size_t)q * stride)]);
            if (aqq > max_diag) {
                max_diag = aqq;
            }
            for (int p = 0; p < q; p++) {
                off_sum += fabs(matrix[(size_t)p + ((size_t)q * stride)]);
            }
        }

        if (off_sum <= 64.0 * eps * ((max_diag > 1.0) ? max_diag : 1.0)) {
            converged = 1;
            break;
        }

        for (int p = 0; p < n - 1; p++) {
            for (int q = p + 1; q < n; q++) {
                const double apq = matrix[(size_t)p + ((size_t)q * stride)];
                const double app = matrix[(size_t)p + ((size_t)p * stride)];
                const double aqq = matrix[(size_t)q + ((size_t)q * stride)];
                const double scale = fabs(app) + fabs(aqq) + 1.0;

                if (fabs(apq) <= 8.0 * eps * scale) {
                    continue;
                }

                const double tau = (aqq - app) / (2.0 * apq);
                const double t =
                    (tau >= 0.0) ? 1.0 / (tau + sqrt(1.0 + (tau * tau))) : -1.0 / (-tau + sqrt(1.0 + (tau * tau)));
                const double c = 1.0 / sqrt(1.0 + (t * t));
                const double s = t * c;

                for (int r = 0; r < n; r++) {
                    if (r == p || r == q) {
                        continue;
                    }

                    const double arp = matrix[(size_t)r + ((size_t)p * stride)];
                    const double arq = matrix[(size_t)r + ((size_t)q * stride)];
                    const double new_rp = (c * arp) - (s * arq);
                    const double new_rq = (s * arp) + (c * arq);

                    matrix[(size_t)r + ((size_t)p * stride)] = new_rp;
                    matrix[(size_t)p + ((size_t)r * stride)] = new_rp;
                    matrix[(size_t)r + ((size_t)q * stride)] = new_rq;
                    matrix[(size_t)q + ((size_t)r * stride)] = new_rq;
                }

                matrix[(size_t)p + ((size_t)p * stride)] = app - (t * apq);
                matrix[(size_t)q + ((size_t)q * stride)] = aqq + (t * apq);
                matrix[(size_t)p + ((size_t)q * stride)] = 0.0;
                matrix[(size_t)q + ((size_t)p * stride)] = 0.0;

                if (eigvecs != NULL) {
                    for (int row = 0; row < n; row++) {
                        const ptrdiff_t left = row + ((ptrdiff_t)p * n);
                        const ptrdiff_t right = row + ((ptrdiff_t)q * n);
                        const double vp = eigvecs[left];
                        const double vq = eigvecs[right];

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

    fb_dstein_sort_ascending(n, eigvals, eigvecs, n);
    return 0;
}

LAPACK_KERNEL FBR_EXPORT void dstein_(const int *n, const double *d, const double *e, const int *m, double *w,
                                      const int *iblock, const int *isplit, double *z, const int *ldz, double *work,
                                      int *iwork, int *ifail, int *info) {
    const int n_val = (n != NULL) ? *n : -1;
    const int m_val = (m != NULL) ? *m : -1;
    const int ldz_val = (ldz != NULL) ? *ldz : 0;
    int block_start = 0;

    (void)work;
    (void)iwork;

    if (info == NULL) {
        return;
    }
    *info = 0;

    if (ifail != NULL && m_val > 0) {
        for (int i = 0; i < m_val; i++) {
            ifail[i] = 0;
        }
    }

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

    for (int j = 1; j < m_val; j++) {
        if (iblock[j] < iblock[j - 1]) {
            *info = -6;
            return;
        }
        if (iblock[j] == iblock[j - 1] && w[j] < w[j - 1]) {
            *info = -6;
            return;
        }
    }

    for (int col = 0; col < m_val; col++) {
        for (int row = 0; row < n_val; row++) {
            z[row + ((ptrdiff_t)col * ldz_val)] = 0.0;
        }
    }

    for (int block = 0; block < n_val; block++) {
        const int block_end = isplit[block] - 1;
        int first_selected = -1;
        int selected_count = 0;
        double *block_eigvals = NULL;
        double *block_eigvecs = NULL;
        int next_local = 0;

        if (block_end < block_start || block_end >= n_val) {
            *info = 1;
            return;
        }

        for (int j = 0; j < m_val; j++) {
            if (iblock[j] == block + 1) {
                if (first_selected < 0) {
                    first_selected = j;
                }
                selected_count++;
            }
        }

        if (selected_count == 0) {
            if (block_end == n_val - 1) {
                break;
            }
            block_start = block_end + 1;
            continue;
        }

        block_eigvals = (double *)malloc((size_t)(block_end - block_start + 1) * sizeof(double));
        block_eigvecs = (double *)malloc((size_t)(block_end - block_start + 1) * (size_t)(block_end - block_start + 1) *
                                         sizeof(double));
        if (block_eigvals == NULL || block_eigvecs == NULL) {
            free(block_eigvals);
            free(block_eigvecs);
            *info = 1;
            return;
        }

        if (fb_dstein_jacobi_eigensystem(block_end - block_start + 1, d + block_start,
                                         (block_end > block_start) ? (e + block_start) : NULL, block_eigvals,
                                         block_eigvecs) != 0) {
            for (int j = 0; j < selected_count; j++) {
                ifail[first_selected + j] = first_selected + j + 1;
            }
            *info += selected_count;
            free(block_eigvals);
            free(block_eigvecs);
            if (block_end == n_val - 1) {
                break;
            }
            block_start = block_end + 1;
            continue;
        }

        for (int j = 0; j < selected_count; j++) {
            const int output_col = first_selected + j;
            int best_index = next_local;
            double best_diff = DBL_MAX;

            if (iblock[output_col] != block + 1) {
                continue;
            }

            for (int local = next_local; local < block_end - block_start + 1; local++) {
                const double diff = fabs(block_eigvals[local] - w[output_col]);
                if (diff < best_diff) {
                    best_diff = diff;
                    best_index = local;
                }
            }

            next_local = best_index + 1;

            for (int row = block_start; row <= block_end; row++) {
                z[row + ((ptrdiff_t)output_col * ldz_val)] =
                    block_eigvecs[(row - block_start) + ((ptrdiff_t)best_index * (block_end - block_start + 1))];
            }
        }

        free(block_eigvals);
        free(block_eigvecs);

        if (block_end == n_val - 1) {
            break;
        }
        block_start = block_end + 1;
    }
}
