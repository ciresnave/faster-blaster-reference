#ifndef FASTER_BLASTER_REFERENCE_LAQP_PIVOT_INTERNAL_H
#define FASTER_BLASTER_REFERENCE_LAQP_PIVOT_INTERNAL_H

#include <stdint.h>
#include <blas_reference.h>
#include <math.h>
#include <string.h>
#include "../../include/complex_math_builtins.h"

static inline int fb_laqp_limit(int m, int n, int offset, int max_steps) {
    int rows = m - offset;
    if (m < 0 || n < 0 || offset < 0 || max_steps < 0) {
        return 0;
    }
    if (rows < 0) {
        rows = 0;
    }
    if (max_steps > n) {
        max_steps = n;
    }
    if (max_steps > rows) {
        max_steps = rows;
    }
    return max_steps;
}

static inline void fb_laqp_init_jpvt(int n, int *jpvt) {
    if (jpvt == NULL) {
        return;
    }
    for (int j = 0; j < n; ++j) {
        if (jpvt[j] == 0) {
            jpvt[j] = j + 1;
        }
    }
}

static inline void fb_laqp_zero_float(float *data, int count) {
    if (data != NULL && count > 0) {
        memset(data, 0, (size_t)count * sizeof(float));
    }
}

static inline void fb_laqp_zero_double(double *data, int count) {
    if (data != NULL && count > 0) {
        memset(data, 0, (size_t)count * sizeof(double));
    }
}

static inline void fb_laqp_zero_cfloat(float _Complex *data, int count) {
    if (data != NULL && count > 0) {
        memset(data, 0, (size_t)count * sizeof(float _Complex));
    }
}

static inline void fb_laqp_zero_cdouble(double _Complex *data, int count) {
    if (data != NULL && count > 0) {
        memset(data, 0, (size_t)count * sizeof(double _Complex));
    }
}

static inline float fb_slaqp_norm(const float *a, int lda, int start_row, int m, int col) {
    float sum = 0.0f;
    for (int row = start_row; row < m; ++row) {
        const float value = a[row + col * lda];
        sum += value * value;
    }
    return sqrtf(sum);
}

static inline double fb_dlaqp_norm(const double *a, int lda, int start_row, int m, int col) {
    double sum = 0.0;
    for (int row = start_row; row < m; ++row) {
        const double value = a[row + col * lda];
        sum += value * value;
    }
    return sqrt(sum);
}

static inline float fb_claqp_norm(const float _Complex *a, int lda, int start_row, int m, int col) {
    float sum = 0.0f;
    for (int row = start_row; row < m; ++row) {
        const float mag = cabsf(a[row + col * lda]);
        sum += mag * mag;
    }
    return sqrtf(sum);
}

static inline double fb_zlaqp_norm(const double _Complex *a, int lda, int start_row, int m, int col) {
    double sum = 0.0;
    for (int row = start_row; row < m; ++row) {
        const double mag = cabs(a[row + col * lda]);
        sum += mag * mag;
    }
    return sqrt(sum);
}

static inline void fb_slaqp_swap_cols(int m, float *a, int lda, int lhs, int rhs) {
    if (lhs == rhs) {
        return;
    }
    for (int row = 0; row < m; ++row) {
        const float tmp = a[row + lhs * lda];
        a[row + lhs * lda] = a[row + rhs * lda];
        a[row + rhs * lda] = tmp;
    }
}

static inline void fb_dlaqp_swap_cols(int m, double *a, int lda, int lhs, int rhs) {
    if (lhs == rhs) {
        return;
    }
    for (int row = 0; row < m; ++row) {
        const double tmp = a[row + lhs * lda];
        a[row + lhs * lda] = a[row + rhs * lda];
        a[row + rhs * lda] = tmp;
    }
}

static inline void fb_claqp_swap_cols(int m, float _Complex *a, int lda, int lhs, int rhs) {
    if (lhs == rhs) {
        return;
    }
    for (int row = 0; row < m; ++row) {
        const float _Complex tmp = a[row + lhs * lda];
        a[row + lhs * lda] = a[row + rhs * lda];
        a[row + rhs * lda] = tmp;
    }
}

static inline void fb_zlaqp_swap_cols(int m, double _Complex *a, int lda, int lhs, int rhs) {
    if (lhs == rhs) {
        return;
    }
    for (int row = 0; row < m; ++row) {
        const double _Complex tmp = a[row + lhs * lda];
        a[row + lhs * lda] = a[row + rhs * lda];
        a[row + rhs * lda] = tmp;
    }
}

static inline void fb_laqp_swap_int(int *values, int lhs, int rhs) {
    if (values != NULL && lhs != rhs) {
        const int tmp = values[lhs];
        values[lhs] = values[rhs];
        values[rhs] = tmp;
    }
}

static inline void fb_laqp_swap_float(float *values, int lhs, int rhs) {
    if (values != NULL && lhs != rhs) {
        const float tmp = values[lhs];
        values[lhs] = values[rhs];
        values[rhs] = tmp;
    }
}

static inline void fb_laqp_swap_double(double *values, int lhs, int rhs) {
    if (values != NULL && lhs != rhs) {
        const double tmp = values[lhs];
        values[lhs] = values[rhs];
        values[rhs] = tmp;
    }
}

static inline void fb_slaqp_recompute_norms(int m, int n, int start_row, const float *a, int lda, float *vn1,
                                            float *vn2, int first_col) {
    if (vn1 == NULL || vn2 == NULL) {
        return;
    }
    for (int col = first_col; col < n; ++col) {
        const float norm = fb_slaqp_norm(a, lda, start_row, m, col);
        vn1[col] = norm;
        vn2[col] = norm;
    }
}

static inline void fb_dlaqp_recompute_norms(int m, int n, int start_row, const double *a, int lda, double *vn1,
                                            double *vn2, int first_col) {
    if (vn1 == NULL || vn2 == NULL) {
        return;
    }
    for (int col = first_col; col < n; ++col) {
        const double norm = fb_dlaqp_norm(a, lda, start_row, m, col);
        vn1[col] = norm;
        vn2[col] = norm;
    }
}

static inline void fb_claqp_recompute_norms(int m, int n, int start_row, const float _Complex *a, int lda, float *vn1,
                                            float *vn2, int first_col) {
    if (vn1 == NULL || vn2 == NULL) {
        return;
    }
    for (int col = first_col; col < n; ++col) {
        const float norm = fb_claqp_norm(a, lda, start_row, m, col);
        vn1[col] = norm;
        vn2[col] = norm;
    }
}

static inline void fb_zlaqp_recompute_norms(int m, int n, int start_row, const double _Complex *a, int lda,
                                            double *vn1, double *vn2, int first_col) {
    if (vn1 == NULL || vn2 == NULL) {
        return;
    }
    for (int col = first_col; col < n; ++col) {
        const double norm = fb_zlaqp_norm(a, lda, start_row, m, col);
        vn1[col] = norm;
        vn2[col] = norm;
    }
}

static inline void fb_slaqp_apply_reflector(int m, int n, int start_row, int col, float *a, int lda, float tau) {
    if (tau == 0.0f) {
        return;
    }
    for (int j = col + 1; j < n; ++j) {
        float dot = a[start_row + j * lda];
        for (int row = start_row + 1; row < m; ++row) {
            dot += a[row + col * lda] * a[row + j * lda];
        }
        const float factor = tau * dot;
        a[start_row + j * lda] -= factor;
        for (int row = start_row + 1; row < m; ++row) {
            a[row + j * lda] -= factor * a[row + col * lda];
        }
    }
}

static inline void fb_dlaqp_apply_reflector(int m, int n, int start_row, int col, double *a, int lda, double tau) {
    if (tau == 0.0) {
        return;
    }
    for (int j = col + 1; j < n; ++j) {
        double dot = a[start_row + j * lda];
        for (int row = start_row + 1; row < m; ++row) {
            dot += a[row + col * lda] * a[row + j * lda];
        }
        const double factor = tau * dot;
        a[start_row + j * lda] -= factor;
        for (int row = start_row + 1; row < m; ++row) {
            a[row + j * lda] -= factor * a[row + col * lda];
        }
    }
}

static inline void fb_claqp_apply_reflector(int m, int n, int start_row, int col, float _Complex *a, int lda,
                                            float _Complex tau) {
    if (cabsf(tau) == 0.0f) {
        return;
    }
    for (int j = col + 1; j < n; ++j) {
        float _Complex dot = a[start_row + j * lda];
        for (int row = start_row + 1; row < m; ++row) {
            dot += conjf(a[row + col * lda]) * a[row + j * lda];
        }
        const float _Complex factor = tau * dot;
        a[start_row + j * lda] -= factor;
        for (int row = start_row + 1; row < m; ++row) {
            a[row + j * lda] -= a[row + col * lda] * factor;
        }
    }
}

static inline void fb_zlaqp_apply_reflector(int m, int n, int start_row, int col, double _Complex *a, int lda,
                                            double _Complex tau) {
    if (cabs(tau) == 0.0) {
        return;
    }
    for (int j = col + 1; j < n; ++j) {
        double _Complex dot = a[start_row + j * lda];
        for (int row = start_row + 1; row < m; ++row) {
            dot += conj(a[row + col * lda]) * a[row + j * lda];
        }
        const double _Complex factor = tau * dot;
        a[start_row + j * lda] -= factor;
        for (int row = start_row + 1; row < m; ++row) {
            a[row + j * lda] -= a[row + col * lda] * factor;
        }
    }
}

static inline int fb_slaqp_panel_qr(int m, int n, int offset, int max_steps, float *a, int lda, int *jpvt, float *tau,
                                    float *vn1, float *vn2) {
    const int limit = fb_laqp_limit(m, n, offset, max_steps);
    const int inc = 1;

    if (a == NULL || lda < (m > 0 ? m : 1)) {
        return 0;
    }

    fb_laqp_init_jpvt(n, jpvt);
    fb_slaqp_recompute_norms(m, n, offset, a, lda, vn1, vn2, 0);

    for (int step = 0; step < limit; ++step) {
        int pivot = step;
        float best = (vn1 != NULL) ? vn1[step] : fb_slaqp_norm(a, lda, offset + step, m, step);
        for (int col = step + 1; col < n; ++col) {
            const float candidate = (vn1 != NULL) ? vn1[col] : fb_slaqp_norm(a, lda, offset + step, m, col);
            if (candidate > best) {
                best = candidate;
                pivot = col;
            }
        }

        fb_slaqp_swap_cols(m, a, lda, step, pivot);
        fb_laqp_swap_int(jpvt, step, pivot);
        fb_laqp_swap_float(vn1, step, pivot);
        fb_laqp_swap_float(vn2, step, pivot);

        const int start_row = offset + step;
        const int rows = m - start_row;
        if (rows <= 0) {
            break;
        }

        if (rows > 1) {
            slarfg_(&rows, &a[start_row + step * lda], &a[start_row + 1 + step * lda], &inc, &tau[step]);
        } else {
            slarfg_(&rows, &a[start_row + step * lda], &a[start_row + step * lda], &inc, &tau[step]);
        }

        const float diagonal = a[start_row + step * lda];
        a[start_row + step * lda] = 1.0f;
        fb_slaqp_apply_reflector(m, n, start_row, step, a, lda, tau[step]);
        a[start_row + step * lda] = diagonal;

        if (vn1 != NULL && vn2 != NULL) {
            vn1[step] = 0.0f;
            vn2[step] = 0.0f;
            fb_slaqp_recompute_norms(m, n, start_row + 1, a, lda, vn1, vn2, step + 1);
        }
    }

    return limit;
}

static inline int fb_dlaqp_panel_qr(int m, int n, int offset, int max_steps, double *a, int lda, int *jpvt,
                                    double *tau, double *vn1, double *vn2) {
    const int limit = fb_laqp_limit(m, n, offset, max_steps);
    const int inc = 1;

    if (a == NULL || lda < (m > 0 ? m : 1)) {
        return 0;
    }

    fb_laqp_init_jpvt(n, jpvt);
    fb_dlaqp_recompute_norms(m, n, offset, a, lda, vn1, vn2, 0);

    for (int step = 0; step < limit; ++step) {
        int pivot = step;
        double best = (vn1 != NULL) ? vn1[step] : fb_dlaqp_norm(a, lda, offset + step, m, step);
        for (int col = step + 1; col < n; ++col) {
            const double candidate = (vn1 != NULL) ? vn1[col] : fb_dlaqp_norm(a, lda, offset + step, m, col);
            if (candidate > best) {
                best = candidate;
                pivot = col;
            }
        }

        fb_dlaqp_swap_cols(m, a, lda, step, pivot);
        fb_laqp_swap_int(jpvt, step, pivot);
        fb_laqp_swap_double(vn1, step, pivot);
        fb_laqp_swap_double(vn2, step, pivot);

        const int start_row = offset + step;
        const int rows = m - start_row;
        if (rows <= 0) {
            break;
        }

        if (rows > 1) {
            dlarfg_(&rows, &a[start_row + step * lda], &a[start_row + 1 + step * lda], &inc, &tau[step]);
        } else {
            dlarfg_(&rows, &a[start_row + step * lda], &a[start_row + step * lda], &inc, &tau[step]);
        }

        const double diagonal = a[start_row + step * lda];
        a[start_row + step * lda] = 1.0;
        fb_dlaqp_apply_reflector(m, n, start_row, step, a, lda, tau[step]);
        a[start_row + step * lda] = diagonal;

        if (vn1 != NULL && vn2 != NULL) {
            vn1[step] = 0.0;
            vn2[step] = 0.0;
            fb_dlaqp_recompute_norms(m, n, start_row + 1, a, lda, vn1, vn2, step + 1);
        }
    }

    return limit;
}

static inline int fb_claqp_panel_qr(int m, int n, int offset, int max_steps, float _Complex *a, int lda, int *jpvt,
                                    float _Complex *tau, float *vn1, float *vn2) {
    const int limit = fb_laqp_limit(m, n, offset, max_steps);
    const int inc = 1;

    if (a == NULL || lda < (m > 0 ? m : 1)) {
        return 0;
    }

    fb_laqp_init_jpvt(n, jpvt);
    fb_claqp_recompute_norms(m, n, offset, a, lda, vn1, vn2, 0);

    for (int step = 0; step < limit; ++step) {
        int pivot = step;
        float best = (vn1 != NULL) ? vn1[step] : fb_claqp_norm(a, lda, offset + step, m, step);
        for (int col = step + 1; col < n; ++col) {
            const float candidate = (vn1 != NULL) ? vn1[col] : fb_claqp_norm(a, lda, offset + step, m, col);
            if (candidate > best) {
                best = candidate;
                pivot = col;
            }
        }

        fb_claqp_swap_cols(m, a, lda, step, pivot);
        fb_laqp_swap_int(jpvt, step, pivot);
        fb_laqp_swap_float(vn1, step, pivot);
        fb_laqp_swap_float(vn2, step, pivot);

        const int start_row = offset + step;
        const int rows = m - start_row;
        if (rows <= 0) {
            break;
        }

        if (rows > 1) {
            clarfg_(&rows, &a[start_row + step * lda], &a[start_row + 1 + step * lda], &inc, &tau[step]);
        } else {
            clarfg_(&rows, &a[start_row + step * lda], &a[start_row + step * lda], &inc, &tau[step]);
        }

        const float _Complex diagonal = a[start_row + step * lda];
        a[start_row + step * lda] = csetf(1.0f, 0.0f);
        fb_claqp_apply_reflector(m, n, start_row, step, a, lda, tau[step]);
        a[start_row + step * lda] = diagonal;

        if (vn1 != NULL && vn2 != NULL) {
            vn1[step] = 0.0f;
            vn2[step] = 0.0f;
            fb_claqp_recompute_norms(m, n, start_row + 1, a, lda, vn1, vn2, step + 1);
        }
    }

    return limit;
}

static inline int fb_zlaqp_panel_qr(int m, int n, int offset, int max_steps, double _Complex *a, int lda, int *jpvt,
                                    double _Complex *tau, double *vn1, double *vn2) {
    const int limit = fb_laqp_limit(m, n, offset, max_steps);
    const int inc = 1;

    if (a == NULL || lda < (m > 0 ? m : 1)) {
        return 0;
    }

    fb_laqp_init_jpvt(n, jpvt);
    fb_zlaqp_recompute_norms(m, n, offset, a, lda, vn1, vn2, 0);

    for (int step = 0; step < limit; ++step) {
        int pivot = step;
        double best = (vn1 != NULL) ? vn1[step] : fb_zlaqp_norm(a, lda, offset + step, m, step);
        for (int col = step + 1; col < n; ++col) {
            const double candidate = (vn1 != NULL) ? vn1[col] : fb_zlaqp_norm(a, lda, offset + step, m, col);
            if (candidate > best) {
                best = candidate;
                pivot = col;
            }
        }

        fb_zlaqp_swap_cols(m, a, lda, step, pivot);
        fb_laqp_swap_int(jpvt, step, pivot);
        fb_laqp_swap_double(vn1, step, pivot);
        fb_laqp_swap_double(vn2, step, pivot);

        const int start_row = offset + step;
        const int rows = m - start_row;
        if (rows <= 0) {
            break;
        }

        if (rows > 1) {
            zlarfg_(&rows, &a[start_row + step * lda], &a[start_row + 1 + step * lda], &inc, &tau[step]);
        } else {
            zlarfg_(&rows, &a[start_row + step * lda], &a[start_row + step * lda], &inc, &tau[step]);
        }

        const double _Complex diagonal = a[start_row + step * lda];
        a[start_row + step * lda] = cset(1.0, 0.0);
        fb_zlaqp_apply_reflector(m, n, start_row, step, a, lda, tau[step]);
        a[start_row + step * lda] = diagonal;

        if (vn1 != NULL && vn2 != NULL) {
            vn1[step] = 0.0;
            vn2[step] = 0.0;
            fb_zlaqp_recompute_norms(m, n, start_row + 1, a, lda, vn1, vn2, step + 1);
        }
    }

    return limit;
}

#endif