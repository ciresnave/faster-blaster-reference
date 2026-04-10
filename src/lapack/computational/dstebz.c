/* Eigenvalue selection for symmetric tridiagonal matrices */
#include <blas_reference.h>
#include <stdint.h>


#include <float.h>
#include <math.h>
#include <stdlib.h>

typedef struct {
    double value;
    int block;
} fb_dstebz_eval_t;

static char fb_dstebz_upper(char value) {
    if (value >= 'a' && value <= 'z') {
        return (char)(value - 'a' + 'A');
    }
    return value;
}

static int fb_dstebz_compute_block_eigs(int n, const double *diag, const double *offdiag, double *eigs) {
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

    for (int sweep = 0; sweep < max_sweeps; sweep++) {
        double off_sum = 0.0;
        double max_diag = 0.0;

        for (int q = 0; q < n; q++) {
            double aqq = fabs(matrix[(size_t)q + ((size_t)q * stride)]);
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
                double apq = matrix[(size_t)p + ((size_t)q * stride)];
                double app = matrix[(size_t)p + ((size_t)p * stride)];
                double aqq = matrix[(size_t)q + ((size_t)q * stride)];
                double scale = fabs(app) + fabs(aqq) + 1.0;

                if (fabs(apq) <= 8.0 * eps * scale) {
                    continue;
                }

                double tau = (aqq - app) / (2.0 * apq);
                double t =
                    (tau >= 0.0) ? 1.0 / (tau + sqrt(1.0 + (tau * tau))) : -1.0 / (-tau + sqrt(1.0 + (tau * tau)));
                double c = 1.0 / sqrt(1.0 + (t * t));
                double s = t * c;

                for (int r = 0; r < n; r++) {
                    if (r == p || r == q) {
                        continue;
                    }

                    double arp = matrix[(size_t)r + ((size_t)p * stride)];
                    double arq = matrix[(size_t)r + ((size_t)q * stride)];
                    double new_rp = (c * arp) - (s * arq);
                    double new_rq = (s * arp) + (c * arq);

                    matrix[(size_t)r + ((size_t)p * stride)] = new_rp;
                    matrix[(size_t)p + ((size_t)r * stride)] = new_rp;
                    matrix[(size_t)r + ((size_t)q * stride)] = new_rq;
                    matrix[(size_t)q + ((size_t)r * stride)] = new_rq;
                }

                matrix[(size_t)p + ((size_t)p * stride)] = app - (t * apq);
                matrix[(size_t)q + ((size_t)q * stride)] = aqq + (t * apq);
                matrix[(size_t)p + ((size_t)q * stride)] = 0.0;
                matrix[(size_t)q + ((size_t)p * stride)] = 0.0;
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
            double tmp = eigs[i];
            eigs[i] = eigs[min_index];
            eigs[min_index] = tmp;
        }
    }

    return 0;
}

static void fb_dstebz_sort_by_value(fb_dstebz_eval_t *values, int count) {
    for (int i = 0; i < count - 1; i++) {
        int min_index = i;

        for (int j = i + 1; j < count; j++) {
            if (values[j].value < values[min_index].value ||
                (values[j].value == values[min_index].value && values[j].block < values[min_index].block)) {
                min_index = j;
            }
        }

        if (min_index != i) {
            fb_dstebz_eval_t tmp = values[i];
            values[i] = values[min_index];
            values[min_index] = tmp;
        }
    }
}

static void fb_dstebz_sort_by_block(fb_dstebz_eval_t *values, int count) {
    for (int i = 0; i < count - 1; i++) {
        int min_index = i;

        for (int j = i + 1; j < count; j++) {
            if (values[j].block < values[min_index].block ||
                (values[j].block == values[min_index].block && values[j].value < values[min_index].value)) {
                min_index = j;
            }
        }

        if (min_index != i) {
            fb_dstebz_eval_t tmp = values[i];
            values[i] = values[min_index];
            values[min_index] = tmp;
        }
    }
}

/* DSTEBZ - reference tridiagonal eigenvalue selection via dense Jacobi solves. */
LAPACK_KERNEL FBR_EXPORT void dstebz_(const char *range, const char *order, const int *n, const double *vl,
                                      const double *vu, const int *il, const int *iu, const double *abstol,
                                      const double *d, const double *e, int *m, int *nsplit, double *w, int *iblock,
                                      int *isplit, double *work, int *iwork, int *info) {
    const char range_val = fb_dstebz_upper((range != NULL) ? range[0] : (char)0);
    const char order_val = fb_dstebz_upper((order != NULL) ? order[0] : (char)0);
    const int n_val = (n != NULL) ? *n : -1;
    int block_count = 0;
    int entry_count = 0;
    int selected_count = 0;
    int block_start = 0;
    fb_dstebz_eval_t *all_entries = NULL;
    fb_dstebz_eval_t *selected_entries = NULL;
    double *block_eigs = NULL;

    (void)abstol;
    (void)work;
    (void)iwork;

    *info = 0;
    *m = 0;
    *nsplit = 0;

    if (range_val != 'A' && range_val != 'V' && range_val != 'I') {
        *info = -1;
        return;
    }
    if (order_val != 'B' && order_val != 'E') {
        *info = -2;
        return;
    }
    if (n_val < 0) {
        *info = -3;
        return;
    }
    if (range_val == 'V' && (vl == NULL || vu == NULL || *vu <= *vl)) {
        *info = -5;
        return;
    }
    if (range_val == 'I' && (il == NULL || *il < 1 || *il > ((n_val > 0) ? n_val : 1))) {
        *info = -6;
        return;
    }
    if (range_val == 'I' && (iu == NULL || *iu < *il || *iu > n_val)) {
        *info = -7;
        return;
    }
    if (n_val == 0) {
        return;
    }
    if (d == NULL || w == NULL || iblock == NULL || isplit == NULL) {
        *info = 1;
        return;
    }
    if (n_val > 1 && e == NULL) {
        *info = 1;
        return;
    }

    for (int i = 0; i < n_val - 1; i++) {
        if (e[i] == 0.0) {
            isplit[block_count] = i + 1;
            block_count++;
        }
    }
    isplit[block_count] = n_val;
    block_count++;
    *nsplit = block_count;

    all_entries = (fb_dstebz_eval_t *)malloc((size_t)n_val * sizeof(fb_dstebz_eval_t));
    selected_entries = (fb_dstebz_eval_t *)malloc((size_t)n_val * sizeof(fb_dstebz_eval_t));
    block_eigs = (double *)malloc((size_t)n_val * sizeof(double));
    if (all_entries == NULL || selected_entries == NULL || block_eigs == NULL) {
        *info = 1;
        free(all_entries);
        free(selected_entries);
        free(block_eigs);
        return;
    }

    for (int block_index = 0; block_index < block_count; block_index++) {
        const int block_end = isplit[block_index] - 1;
        const int block_size = block_end - block_start + 1;
        const double *block_offdiag = (block_size > 1) ? (e + block_start) : NULL;

        if (fb_dstebz_compute_block_eigs(block_size, d + block_start, block_offdiag, block_eigs) != 0) {
            *info = 1;
            free(all_entries);
            free(selected_entries);
            free(block_eigs);
            return;
        }

        for (int j = 0; j < block_size; j++) {
            all_entries[entry_count].value = block_eigs[j];
            all_entries[entry_count].block = block_index + 1;
            entry_count++;
        }

        block_start = block_end + 1;
    }

    fb_dstebz_sort_by_value(all_entries, entry_count);

    if (range_val == 'A') {
        for (int i = 0; i < entry_count; i++) {
            selected_entries[selected_count++] = all_entries[i];
        }
    } else if (range_val == 'V') {
        for (int i = 0; i < entry_count; i++) {
            if (all_entries[i].value > *vl && all_entries[i].value <= *vu) {
                selected_entries[selected_count++] = all_entries[i];
            }
        }
    } else {
        for (int i = *il - 1; i < *iu; i++) {
            selected_entries[selected_count++] = all_entries[i];
        }
    }

    if (order_val == 'B') {
        fb_dstebz_sort_by_block(selected_entries, selected_count);
    }

    for (int i = 0; i < selected_count; i++) {
        w[i] = selected_entries[i].value;
        iblock[i] = selected_entries[i].block;
    }
    *m = selected_count;

    free(all_entries);
    free(selected_entries);
    free(block_eigs);
}

