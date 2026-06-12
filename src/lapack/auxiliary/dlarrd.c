#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

extern void xerbla_(char *srname, int *info);

typedef struct {
    double value;
    int block;
    int index_in_block;
    int selected;
} fb_dlarrd_entry_t;

static char fb_dlarrd_lower(char value) {
    if (value >= 'A' && value <= 'Z') {
        return (char)(value - 'A' + 'a');
    }
    return value;
}

static void fb_dlarrd_fill_gers(int n, const double *d, const double *e, double *gers) {
    if (gers == NULL) {
        return;
    }

    for (int index = 0; index < n; ++index) {
        double radius = 0.0;

        if (e != NULL) {
            if (index > 0) {
                radius += fabs(e[index - 1]);
            }
            if (index < n - 1) {
                radius += fabs(e[index]);
            }
        }

        gers[2 * index] = d[index] - radius;
        gers[2 * index + 1] = d[index] + radius;
    }
}

static int fb_dlarrd_has_valid_splits(int n, int split_count, const int *isplit) {
    if (split_count <= 0 || isplit == NULL || isplit[split_count - 1] != n) {
        return 0;
    }

    for (int index = 0; index < split_count; ++index) {
        if (isplit[index] <= 0 || (index > 0 && isplit[index] <= isplit[index - 1])) {
            return 0;
        }
    }

    return 1;
}

static int fb_dlarrd_detect_splits(int n, const double *e, const double *e2, double pivmin, int *isplit) {
    const double pivot_floor = fmax(pivmin, 0.0);
    const double offdiag_floor = sqrt(pivot_floor);
    int split_count = 0;

    if (n <= 0) {
        return 0;
    }

    if (isplit == NULL) {
        return 1;
    }

    for (int index = 0; index < n - 1; ++index) {
        const double offdiag = (e != NULL) ? fabs(e[index]) : 0.0;
        const double offdiag_sq = (e2 != NULL) ? fabs(e2[index]) : (offdiag * offdiag);

        if (offdiag == 0.0 || offdiag_sq <= pivot_floor || offdiag <= offdiag_floor) {
            isplit[split_count++] = index + 1;
        }
    }

    isplit[split_count++] = n;
    return split_count;
}

static void fb_dlarrd_sort_values(double *values, int count) {
    for (int left = 1; left < count; ++left) {
        double value = values[left];
        int right = left - 1;

        while (right >= 0 && values[right] > value) {
            values[right + 1] = values[right];
            --right;
        }

        values[right + 1] = value;
    }
}

static void fb_dlarrd_sort_indices(const fb_dlarrd_entry_t *entries, int *indices, int count) {
    for (int left = 1; left < count; ++left) {
        int entry_index = indices[left];
        int right = left - 1;

        while (right >= 0 && entries[indices[right]].value > entries[entry_index].value) {
            indices[right + 1] = indices[right];
            --right;
        }

        indices[right + 1] = entry_index;
    }
}

static int fb_dlarrd_compute_block_eigenvalues(int block_size, const double *diag, const double *offdiag,
                                               double *values) {
    const int max_sweeps = 64 * block_size * block_size;
    const double epsilon = 2.2204460492503131e-16;
    double *matrix;

    if (block_size <= 0) {
        return 0;
    }

    matrix = (double *)calloc((size_t)block_size * (size_t)block_size, sizeof(double));
    if (matrix == NULL) {
        return -1;
    }

    for (int row = 0; row < block_size; ++row) {
        matrix[row * block_size + row] = diag[row];
        if (row < block_size - 1) {
            matrix[row * block_size + row + 1] = offdiag[row];
            matrix[(row + 1) * block_size + row] = offdiag[row];
        }
    }

    for (int sweep = 0; sweep < max_sweeps; ++sweep) {
        double diagonal_norm = 0.0;
        double max_offdiag = 0.0;
        int pivot_row = 0;
        int pivot_col = 0;

        for (int row = 0; row < block_size; ++row) {
            diagonal_norm = fmax(diagonal_norm, fabs(matrix[row * block_size + row]));
            for (int col = row + 1; col < block_size; ++col) {
                const double offdiag_value = fabs(matrix[row * block_size + col]);

                if (offdiag_value > max_offdiag) {
                    max_offdiag = offdiag_value;
                    pivot_row = row;
                    pivot_col = col;
                }
            }
        }

        if (max_offdiag <= fmax(32.0 * epsilon * fmax(diagonal_norm, 1.0), epsilon)) {
            break;
        }

        const double app = matrix[pivot_row * block_size + pivot_row];
        const double aqq = matrix[pivot_col * block_size + pivot_col];
        const double apq = matrix[pivot_row * block_size + pivot_col];
        const double tau = (aqq - app) / (2.0 * apq);
        const double tangent = (tau == 0.0) ? 1.0 : copysign(1.0, tau) / (fabs(tau) + sqrt(1.0 + tau * tau));
        const double cosine = 1.0 / sqrt(1.0 + tangent * tangent);
        const double sine = tangent * cosine;
        const double new_app = app - tangent * apq;
        const double new_aqq = aqq + tangent * apq;

        for (int index = 0; index < block_size; ++index) {
            if (index != pivot_row && index != pivot_col) {
                const double aip = matrix[index * block_size + pivot_row];
                const double aiq = matrix[index * block_size + pivot_col];
                const double updated_aip = cosine * aip - sine * aiq;
                const double updated_aiq = sine * aip + cosine * aiq;

                matrix[index * block_size + pivot_row] = updated_aip;
                matrix[pivot_row * block_size + index] = updated_aip;
                matrix[index * block_size + pivot_col] = updated_aiq;
                matrix[pivot_col * block_size + index] = updated_aiq;
            }
        }

        matrix[pivot_row * block_size + pivot_row] = new_app;
        matrix[pivot_col * block_size + pivot_col] = new_aqq;
        matrix[pivot_row * block_size + pivot_col] = 0.0;
        matrix[pivot_col * block_size + pivot_row] = 0.0;
    }

    for (int index = 0; index < block_size; ++index) {
        values[index] = matrix[index * block_size + index];
    }

    fb_dlarrd_sort_values(values, block_size);
    free(matrix);
    return 0;
}

LAPACK_AUX FBR_EXPORT void dlarrd_(const char *range, const char *order, const int *n, const double *vl,
                                   const double *vu, const int *il, const int *iu, double *gers, const double *reltol,
                                   const double *d, const double *e, const double *e2, const double *pivmin,
                                   int *nsplit, int *isplit, int *m, double *w, double *werr, double *wl, double *wu,
                                   int *iblock, int *indexw, double *work, int *iwork, int *info) {
    char srname[] = "DLARRD";
    const char range_code = fb_dlarrd_lower(*range);
    const char order_code = fb_dlarrd_lower(*order);
    const int n_value = *n;
    const double reltol_value = *reltol;
    const double pivmin_value = *pivmin;
    double global_lower = 0.0;
    double global_upper = 0.0;
    int split_count;
    int total_entries = 0;
    fb_dlarrd_entry_t *entries = NULL;
    int *global_order = NULL;

    (void)work;
    (void)iwork;

    *info = 0;
    *m = 0;
    *wl = 0.0;
    *wu = 0.0;

    if (range_code != 'a' && range_code != 'v' && range_code != 'i') {
        *info = -1;
    } else if (order_code != 'b' && order_code != 'e') {
        *info = -2;
    } else if (n_value < 0) {
        *info = -3;
    } else if (range_code == 'v' && *vl >= *vu) {
        *info = -5;
    } else if (range_code == 'i' && (*il < 1 || *il > ((n_value > 0) ? n_value : 1))) {
        *info = -6;
    } else if (range_code == 'i' && (*iu < ((n_value < *il) ? n_value : *il) || *iu > n_value)) {
        *info = -7;
    }

    if (*info != 0) {
        int parameter = -*info;
        xerbla_(srname, &parameter);
        return;
    }

    if (n_value == 0) {
        if (nsplit != NULL) {
            *nsplit = 0;
        }
        return;
    }

    fb_dlarrd_fill_gers(n_value, d, e, gers);
    if (gers != NULL) {
        global_lower = gers[0];
        global_upper = gers[1];
        for (int index = 1; index < n_value; ++index) {
            global_lower = fmin(global_lower, gers[2 * index]);
            global_upper = fmax(global_upper, gers[2 * index + 1]);
        }
    }

    if (fb_dlarrd_has_valid_splits(n_value, (nsplit != NULL) ? *nsplit : 0, isplit)) {
        split_count = *nsplit;
    } else {
        split_count = fb_dlarrd_detect_splits(n_value, e, e2, pivmin_value, isplit);
        if (nsplit != NULL) {
            *nsplit = split_count;
        }
    }
    if (split_count <= 0) {
        split_count = 1;
        if (nsplit != NULL) {
            *nsplit = 1;
        }
        if (isplit != NULL) {
            isplit[0] = n_value;
        }
    }

    entries = (fb_dlarrd_entry_t *)calloc((size_t)n_value, sizeof(fb_dlarrd_entry_t));
    global_order = (int *)calloc((size_t)n_value, sizeof(int));
    if (entries == NULL || global_order == NULL) {
        *info = 1;
        free(entries);
        free(global_order);
        return;
    }

    for (int block = 0, block_start = 0; block < split_count; ++block) {
        const int block_end = isplit[block] - 1;
        const int block_size = block_end - block_start + 1;
        double *block_values;

        block_values = (double *)calloc((size_t)block_size, sizeof(double));
        if (block_values == NULL) {
            *info = 1;
            free(entries);
            free(global_order);
            return;
        }

        if (fb_dlarrd_compute_block_eigenvalues(block_size, d + block_start, e + block_start, block_values) != 0) {
            *info = 1;
            free(block_values);
            free(entries);
            free(global_order);
            return;
        }

        for (int index = 0; index < block_size; ++index) {
            entries[total_entries].value = block_values[index];
            entries[total_entries].block = block + 1;
            entries[total_entries].index_in_block = index + 1;
            entries[total_entries].selected = 0;
            global_order[total_entries] = total_entries;
            ++total_entries;
        }

        free(block_values);
        block_start = block_end + 1;
    }

    fb_dlarrd_sort_indices(entries, global_order, total_entries);

    if (range_code == 'a' || (range_code == 'i' && *il == 1 && *iu == n_value)) {
        for (int index = 0; index < total_entries; ++index) {
            entries[index].selected = 1;
        }
    } else if (range_code == 'v') {
        for (int index = 0; index < total_entries; ++index) {
            entries[index].selected = (entries[index].value > *vl && entries[index].value <= *vu);
        }
    } else {
        for (int index = *il - 1; index <= *iu - 1; ++index) {
            entries[global_order[index]].selected = 1;
        }
    }

    if (range_code == 'v') {
        *wl = *vl;
        *wu = *vu;
    } else if (range_code == 'a' || (range_code == 'i' && *il == 1 && *iu == n_value)) {
        *wl = global_lower;
        *wu = global_upper;
    } else {
        const double lower_error = fmax(fabs(entries[global_order[*il - 1]].value) * reltol_value, pivmin_value);
        const double upper_error = fmax(fabs(entries[global_order[*iu - 1]].value) * reltol_value, pivmin_value);

        *wl = entries[global_order[*il - 1]].value - lower_error;
        *wu = entries[global_order[*iu - 1]].value + upper_error;
    }

    if (order_code == 'e') {
        for (int index = 0; index < total_entries; ++index) {
            const fb_dlarrd_entry_t *entry = &entries[global_order[index]];

            if (entry->selected) {
                const double error = fmax(fabs(entry->value) * reltol_value, pivmin_value);
                w[*m] = entry->value;
                werr[*m] = error;
                iblock[*m] = entry->block;
                indexw[*m] = entry->index_in_block;
                ++(*m);
            }
        }
    } else {
        for (int index = 0; index < total_entries; ++index) {
            if (entries[index].selected) {
                const double error = fmax(fabs(entries[index].value) * reltol_value, pivmin_value);
                w[*m] = entries[index].value;
                werr[*m] = error;
                iblock[*m] = entries[index].block;
                indexw[*m] = entries[index].index_in_block;
                ++(*m);
            }
        }
    }

    free(entries);
    free(global_order);
}
