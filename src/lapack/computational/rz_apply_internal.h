#ifndef FBR_RZ_APPLY_INTERNAL_H
#define FBR_RZ_APPLY_INTERNAL_H

#include <stddef.h>

static inline int fb_rz_is_left(const char *side) {
    return side != NULL && (*side == 'L' || *side == 'l');
}

static inline int fb_rz_is_right(const char *side) {
    return side != NULL && (*side == 'R' || *side == 'r');
}

static inline int fb_rz_real_notrans(const char *trans) {
    return trans != NULL && (*trans == 'N' || *trans == 'n');
}

static inline int fb_rz_real_trans(const char *trans) {
    return trans != NULL && (*trans == 'T' || *trans == 't');
}

static inline int fb_rz_complex_notrans(const char *trans) {
    return trans != NULL && (*trans == 'N' || *trans == 'n');
}

static inline int fb_rz_complex_conjtrans(const char *trans) {
    return trans != NULL && (*trans == 'C' || *trans == 'c');
}

static inline int fb_cfloat_is_zero(float _Complex value) {
    return __real__ value == 0.0F && __imag__ value == 0.0F;
}

static inline int fb_cdouble_is_zero(double _Complex value) {
    return __real__ value == 0.0 && __imag__ value == 0.0;
}

static inline float _Complex fb_cfloat_conj(float _Complex value) {
    float _Complex result = value;
    __imag__ result = -__imag__ result;
    return result;
}

static inline double _Complex fb_cdouble_conj(double _Complex value) {
    double _Complex result = value;
    __imag__ result = -__imag__ result;
    return result;
}

static inline void fb_apply_rz_reflector_right_float(int rows, int cols, int l, const float *tail, int stride,
                                                     float tau, float *c, int ldc) {
    if (tau == 0.0F || rows <= 0 || cols <= 0 || l < 0 || l >= cols) {
        return;
    }

    int tail_start = cols - l;
    for (int row = 0; row < rows; ++row) {
        float w = c[row];
        for (int offset = 0; offset < l; ++offset) {
            w += c[row + (tail_start + offset) * ldc] * tail[offset * stride];
        }
        w *= tau;
        c[row] -= w;
        for (int offset = 0; offset < l; ++offset) {
            c[row + (tail_start + offset) * ldc] -= w * tail[offset * stride];
        }
    }
}

static inline void fb_apply_rz_reflector_left_float(int rows, int cols, int l, const float *tail, int stride, float tau,
                                                    float *c, int ldc) {
    if (tau == 0.0F || rows <= 0 || cols <= 0 || l < 0 || l >= rows) {
        return;
    }

    int tail_start = rows - l;
    for (int col = 0; col < cols; ++col) {
        float w = c[col * ldc];
        for (int offset = 0; offset < l; ++offset) {
            w += tail[offset * stride] * c[tail_start + offset + col * ldc];
        }
        w *= tau;
        c[col * ldc] -= w;
        for (int offset = 0; offset < l; ++offset) {
            c[tail_start + offset + col * ldc] -= tail[offset * stride] * w;
        }
    }
}

static inline void fb_apply_rz_reflector_right_double(int rows, int cols, int l, const double *tail, int stride,
                                                      double tau, double *c, int ldc) {
    if (tau == 0.0 || rows <= 0 || cols <= 0 || l < 0 || l >= cols) {
        return;
    }

    int tail_start = cols - l;
    for (int row = 0; row < rows; ++row) {
        double w = c[row];
        for (int offset = 0; offset < l; ++offset) {
            w += c[row + (tail_start + offset) * ldc] * tail[offset * stride];
        }
        w *= tau;
        c[row] -= w;
        for (int offset = 0; offset < l; ++offset) {
            c[row + (tail_start + offset) * ldc] -= w * tail[offset * stride];
        }
    }
}

static inline void fb_apply_rz_reflector_left_double(int rows, int cols, int l, const double *tail, int stride,
                                                     double tau, double *c, int ldc) {
    if (tau == 0.0 || rows <= 0 || cols <= 0 || l < 0 || l >= rows) {
        return;
    }

    int tail_start = rows - l;
    for (int col = 0; col < cols; ++col) {
        double w = c[col * ldc];
        for (int offset = 0; offset < l; ++offset) {
            w += tail[offset * stride] * c[tail_start + offset + col * ldc];
        }
        w *= tau;
        c[col * ldc] -= w;
        for (int offset = 0; offset < l; ++offset) {
            c[tail_start + offset + col * ldc] -= tail[offset * stride] * w;
        }
    }
}

static inline void fb_apply_rz_reflector_right_cfloat(int rows, int cols, int l, const float _Complex *tail, int stride,
                                                      float _Complex tau, float _Complex *c, int ldc) {
    if (fb_cfloat_is_zero(tau) || rows <= 0 || cols <= 0 || l < 0 || l >= cols) {
        return;
    }

    int tail_start = cols - l;
    for (int row = 0; row < rows; ++row) {
        float _Complex w = c[row];
        for (int offset = 0; offset < l; ++offset) {
            w += c[row + (tail_start + offset) * ldc] * tail[offset * stride];
        }
        w *= tau;
        c[row] -= w;
        for (int offset = 0; offset < l; ++offset) {
            c[row + (tail_start + offset) * ldc] -= w * fb_cfloat_conj(tail[offset * stride]);
        }
    }
}

static inline void fb_apply_rz_reflector_left_cfloat(int rows, int cols, int l, const float _Complex *tail, int stride,
                                                     float _Complex tau, float _Complex *c, int ldc) {
    if (fb_cfloat_is_zero(tau) || rows <= 0 || cols <= 0 || l < 0 || l >= rows) {
        return;
    }

    int tail_start = rows - l;
    for (int col = 0; col < cols; ++col) {
        float _Complex w = c[col * ldc];
        for (int offset = 0; offset < l; ++offset) {
            w += fb_cfloat_conj(tail[offset * stride]) * c[tail_start + offset + col * ldc];
        }
        w *= tau;
        c[col * ldc] -= w;
        for (int offset = 0; offset < l; ++offset) {
            c[tail_start + offset + col * ldc] -= tail[offset * stride] * w;
        }
    }
}

static inline void fb_apply_rz_reflector_right_cdouble(int rows, int cols, int l, const double _Complex *tail,
                                                       int stride, double _Complex tau, double _Complex *c, int ldc) {
    if (fb_cdouble_is_zero(tau) || rows <= 0 || cols <= 0 || l < 0 || l >= cols) {
        return;
    }

    int tail_start = cols - l;
    for (int row = 0; row < rows; ++row) {
        double _Complex w = c[row];
        for (int offset = 0; offset < l; ++offset) {
            w += c[row + (tail_start + offset) * ldc] * tail[offset * stride];
        }
        w *= tau;
        c[row] -= w;
        for (int offset = 0; offset < l; ++offset) {
            c[row + (tail_start + offset) * ldc] -= w * fb_cdouble_conj(tail[offset * stride]);
        }
    }
}

static inline void fb_apply_rz_reflector_left_cdouble(int rows, int cols, int l, const double _Complex *tail,
                                                      int stride, double _Complex tau, double _Complex *c, int ldc) {
    if (fb_cdouble_is_zero(tau) || rows <= 0 || cols <= 0 || l < 0 || l >= rows) {
        return;
    }

    int tail_start = rows - l;
    for (int col = 0; col < cols; ++col) {
        double _Complex w = c[col * ldc];
        for (int offset = 0; offset < l; ++offset) {
            w += fb_cdouble_conj(tail[offset * stride]) * c[tail_start + offset + col * ldc];
        }
        w *= tau;
        c[col * ldc] -= w;
        for (int offset = 0; offset < l; ++offset) {
            c[tail_start + offset + col * ldc] -= tail[offset * stride] * w;
        }
    }
}

static inline void fb_sormr3_impl(const char *side, const char *trans, int m, int n, int k, int l, const float *a,
                                  int lda, const float *tau, float *c, int ldc, int *info) {
    int left = fb_rz_is_left(side);
    int notran = fb_rz_real_notrans(trans);
    int nq = left ? m : n;

    *info = 0;
    if (!left && !fb_rz_is_right(side)) {
        *info = -1;
    } else if (!notran && !fb_rz_real_trans(trans)) {
        *info = -2;
    } else if (m < 0) {
        *info = -3;
    } else if (n < 0) {
        *info = -4;
    } else if (k < 0 || k > nq) {
        *info = -5;
    } else if (l < 0 || (left ? l > m : l > n)) {
        *info = -6;
    } else if (lda < (k > 0 ? k : 1)) {
        *info = -8;
    } else if (ldc < (m > 0 ? m : 1)) {
        *info = -11;
    }
    if (*info != 0 || m == 0 || n == 0 || k == 0) {
        return;
    }

    int ja = (left ? m : n) - l;
    int start = ((left && !notran) || (!left && notran)) ? 0 : (k - 1);
    int stop = ((left && !notran) || (!left && notran)) ? k : -1;
    int step = ((left && !notran) || (!left && notran)) ? 1 : -1;

    for (int index = start; index != stop; index += step) {
        const float *tail = (l > 0) ? (a + index + (long long)ja * lda) : NULL;
        if (left) {
            fb_apply_rz_reflector_left_float(m - index, n, l, tail, lda, tau[index], c + index, ldc);
        } else {
            fb_apply_rz_reflector_right_float(m, n - index, l, tail, lda, tau[index], c + (long long)index * ldc, ldc);
        }
    }
}

static inline void fb_dormr3_impl(const char *side, const char *trans, int m, int n, int k, int l, const double *a,
                                  int lda, const double *tau, double *c, int ldc, int *info) {
    int left = fb_rz_is_left(side);
    int notran = fb_rz_real_notrans(trans);
    int nq = left ? m : n;

    *info = 0;
    if (!left && !fb_rz_is_right(side)) {
        *info = -1;
    } else if (!notran && !fb_rz_real_trans(trans)) {
        *info = -2;
    } else if (m < 0) {
        *info = -3;
    } else if (n < 0) {
        *info = -4;
    } else if (k < 0 || k > nq) {
        *info = -5;
    } else if (l < 0 || (left ? l > m : l > n)) {
        *info = -6;
    } else if (lda < (k > 0 ? k : 1)) {
        *info = -8;
    } else if (ldc < (m > 0 ? m : 1)) {
        *info = -11;
    }
    if (*info != 0 || m == 0 || n == 0 || k == 0) {
        return;
    }

    int ja = (left ? m : n) - l;
    int start = ((left && !notran) || (!left && notran)) ? 0 : (k - 1);
    int stop = ((left && !notran) || (!left && notran)) ? k : -1;
    int step = ((left && !notran) || (!left && notran)) ? 1 : -1;

    for (int index = start; index != stop; index += step) {
        const double *tail = (l > 0) ? (a + index + (long long)ja * lda) : NULL;
        if (left) {
            fb_apply_rz_reflector_left_double(m - index, n, l, tail, lda, tau[index], c + index, ldc);
        } else {
            fb_apply_rz_reflector_right_double(m, n - index, l, tail, lda, tau[index], c + (long long)index * ldc, ldc);
        }
    }
}

static inline void fb_cunmr3_impl(const char *side, const char *trans, int m, int n, int k, int l,
                                  const float _Complex *a, int lda, const float _Complex *tau, float _Complex *c,
                                  int ldc, int *info) {
    int left = fb_rz_is_left(side);
    int notran = fb_rz_complex_notrans(trans);
    int nq = left ? m : n;

    *info = 0;
    if (!left && !fb_rz_is_right(side)) {
        *info = -1;
    } else if (!notran && !fb_rz_complex_conjtrans(trans)) {
        *info = -2;
    } else if (m < 0) {
        *info = -3;
    } else if (n < 0) {
        *info = -4;
    } else if (k < 0 || k > nq) {
        *info = -5;
    } else if (l < 0 || (left ? l > m : l > n)) {
        *info = -6;
    } else if (lda < (k > 0 ? k : 1)) {
        *info = -8;
    } else if (ldc < (m > 0 ? m : 1)) {
        *info = -11;
    }
    if (*info != 0 || m == 0 || n == 0 || k == 0) {
        return;
    }

    int ja = (left ? m : n) - l;
    int start = ((left && !notran) || (!left && notran)) ? 0 : (k - 1);
    int stop = ((left && !notran) || (!left && notran)) ? k : -1;
    int step = ((left && !notran) || (!left && notran)) ? 1 : -1;

    for (int index = start; index != stop; index += step) {
        float _Complex tau_i = notran ? tau[index] : fb_cfloat_conj(tau[index]);
        const float _Complex *tail = (l > 0) ? (a + index + (long long)ja * lda) : NULL;
        if (left) {
            fb_apply_rz_reflector_left_cfloat(m - index, n, l, tail, lda, tau_i, c + index, ldc);
        } else {
            fb_apply_rz_reflector_right_cfloat(m, n - index, l, tail, lda, tau_i, c + (long long)index * ldc, ldc);
        }
    }
}

static inline void fb_zunmr3_impl(const char *side, const char *trans, int m, int n, int k, int l,
                                  const double _Complex *a, int lda, const double _Complex *tau, double _Complex *c,
                                  int ldc, int *info) {
    int left = fb_rz_is_left(side);
    int notran = fb_rz_complex_notrans(trans);
    int nq = left ? m : n;

    *info = 0;
    if (!left && !fb_rz_is_right(side)) {
        *info = -1;
    } else if (!notran && !fb_rz_complex_conjtrans(trans)) {
        *info = -2;
    } else if (m < 0) {
        *info = -3;
    } else if (n < 0) {
        *info = -4;
    } else if (k < 0 || k > nq) {
        *info = -5;
    } else if (l < 0 || (left ? l > m : l > n)) {
        *info = -6;
    } else if (lda < (k > 0 ? k : 1)) {
        *info = -8;
    } else if (ldc < (m > 0 ? m : 1)) {
        *info = -11;
    }
    if (*info != 0 || m == 0 || n == 0 || k == 0) {
        return;
    }

    int ja = (left ? m : n) - l;
    int start = ((left && !notran) || (!left && notran)) ? 0 : (k - 1);
    int stop = ((left && !notran) || (!left && notran)) ? k : -1;
    int step = ((left && !notran) || (!left && notran)) ? 1 : -1;

    for (int index = start; index != stop; index += step) {
        double _Complex tau_i = notran ? tau[index] : fb_cdouble_conj(tau[index]);
        const double _Complex *tail = (l > 0) ? (a + index + (long long)ja * lda) : NULL;
        if (left) {
            fb_apply_rz_reflector_left_cdouble(m - index, n, l, tail, lda, tau_i, c + index, ldc);
        } else {
            fb_apply_rz_reflector_right_cdouble(m, n - index, l, tail, lda, tau_i, c + (long long)index * ldc, ldc);
        }
    }
}

#endif