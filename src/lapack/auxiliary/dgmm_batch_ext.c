#include <blas_reference.h>

static int fb_abs_int(int value) {
    return (value < 0) ? -value : value;
}

static int fb_diag_start(int len, int inc) {
    return (inc > 0) ? 0 : (1 - len) * inc;
}

static char fb_normalize_side(char side) {
    if (side >= 'a' && side <= 'z') {
        return (char)(side - ('a' - 'A'));
    }
    return side;
}

static int fb_is_left_side(char side) {
    char normalized = fb_normalize_side(side);
    return normalized == 'L';
}

static int fb_is_valid_side(char side) {
    char normalized = fb_normalize_side(side);
    return normalized == 'L' || normalized == 'R';
}

static void fb_sdgmm_apply(char side, int m, int n, const float *a, int lda, const float *x, int incx, float *b,
                           int ldb) {
    if (m <= 0 || n <= 0 || !a || !x || !b || !fb_is_valid_side(side)) {
        return;
    }

    int left = fb_is_left_side(side);
    int ix0 = fb_diag_start(left ? m : n, incx);

    if (left) {
        for (int j = 0; j < n; j++) {
            int ix = ix0;
            for (int i = 0; i < m; i++) {
                b[(i + (j * ldb))] = x[ix] * a[(i + (j * lda))];
                ix += incx;
            }
        }
    } else {
        int ix = ix0;
        for (int j = 0; j < n; j++) {
            float diagonal = x[ix];
            for (int i = 0; i < m; i++) {
                b[(i + (j * ldb))] = a[(i + (j * lda))] * diagonal;
            }
            ix += incx;
        }
    }
}

static void fb_ddgmm_apply(char side, int m, int n, const double *a, int lda, const double *x, int incx, double *b,
                           int ldb) {
    if (m <= 0 || n <= 0 || !a || !x || !b || !fb_is_valid_side(side)) {
        return;
    }

    int left = fb_is_left_side(side);
    int ix0 = fb_diag_start(left ? m : n, incx);

    if (left) {
        for (int j = 0; j < n; j++) {
            int ix = ix0;
            for (int i = 0; i < m; i++) {
                b[(i + (j * ldb))] = x[ix] * a[(i + (j * lda))];
                ix += incx;
            }
        }
    } else {
        int ix = ix0;
        for (int j = 0; j < n; j++) {
            double diagonal = x[ix];
            for (int i = 0; i < m; i++) {
                b[(i + (j * ldb))] = a[(i + (j * lda))] * diagonal;
            }
            ix += incx;
        }
    }
}

static void fb_cdgmm_apply(char side, int m, int n, const float _Complex *a, int lda, const float _Complex *x,
                           int incx, float _Complex *b, int ldb) {
    if (m <= 0 || n <= 0 || !a || !x || !b || !fb_is_valid_side(side)) {
        return;
    }

    int left = fb_is_left_side(side);
    int ix0 = fb_diag_start(left ? m : n, incx);

    if (left) {
        for (int j = 0; j < n; j++) {
            int ix = ix0;
            for (int i = 0; i < m; i++) {
                b[(i + (j * ldb))] = x[ix] * a[(i + (j * lda))];
                ix += incx;
            }
        }
    } else {
        int ix = ix0;
        for (int j = 0; j < n; j++) {
            float _Complex diagonal = x[ix];
            for (int i = 0; i < m; i++) {
                b[(i + (j * ldb))] = a[(i + (j * lda))] * diagonal;
            }
            ix += incx;
        }
    }
}

static void fb_zdgmm_apply(char side, int m, int n, const double _Complex *a, int lda, const double _Complex *x,
                           int incx, double _Complex *b, int ldb) {
    if (m <= 0 || n <= 0 || !a || !x || !b || !fb_is_valid_side(side)) {
        return;
    }

    int left = fb_is_left_side(side);
    int ix0 = fb_diag_start(left ? m : n, incx);

    if (left) {
        for (int j = 0; j < n; j++) {
            int ix = ix0;
            for (int i = 0; i < m; i++) {
                b[(i + (j * ldb))] = x[ix] * a[(i + (j * lda))];
                ix += incx;
            }
        }
    } else {
        int ix = ix0;
        for (int j = 0; j < n; j++) {
            double _Complex diagonal = x[ix];
            for (int i = 0; i < m; i++) {
                b[(i + (j * ldb))] = a[(i + (j * lda))] * diagonal;
            }
            ix += incx;
        }
    }
}
FBR_EXPORT void sdgmm_batch(char side, int m, int n, const float *a, int lda, const float *x, int incx, float *b,
                            int ldb, int batch_count) {
    if (batch_count <= 0 || m <= 0 || n <= 0 || !fb_is_valid_side(side)) {
        return;
    }

    int left = fb_is_left_side(side);
    long long step_a = (long long)lda * (long long)n;
    long long step_x = (long long)(left ? m : n) * (long long)fb_abs_int(incx);
    long long step_b = (long long)ldb * (long long)n;

    for (int batch_index = 0; batch_index < batch_count; batch_index++) {
        fb_sdgmm_apply(side, m, n, a + ((long long)batch_index * step_a), lda, x + ((long long)batch_index * step_x),
                       incx, b + ((long long)batch_index * step_b), ldb);
    }
}
FBR_EXPORT void ddgmm_batch(char side, int m, int n, const double *a, int lda, const double *x, int incx, double *b,
                            int ldb, int batch_count) {
    if (batch_count <= 0 || m <= 0 || n <= 0 || !fb_is_valid_side(side)) {
        return;
    }

    int left = fb_is_left_side(side);
    long long step_a = (long long)lda * (long long)n;
    long long step_x = (long long)(left ? m : n) * (long long)fb_abs_int(incx);
    long long step_b = (long long)ldb * (long long)n;

    for (int batch_index = 0; batch_index < batch_count; batch_index++) {
        fb_ddgmm_apply(side, m, n, a + ((long long)batch_index * step_a), lda, x + ((long long)batch_index * step_x),
                       incx, b + ((long long)batch_index * step_b), ldb);
    }
}
FBR_EXPORT void cdgmm_batch(char side, int m, int n, const float _Complex *a, int lda, const float _Complex *x,
                            int incx, float _Complex *b, int ldb, int batch_count) {
    if (batch_count <= 0 || m <= 0 || n <= 0 || !fb_is_valid_side(side)) {
        return;
    }

    int left = fb_is_left_side(side);
    long long step_a = (long long)lda * (long long)n;
    long long step_x = (long long)(left ? m : n) * (long long)fb_abs_int(incx);
    long long step_b = (long long)ldb * (long long)n;

    for (int batch_index = 0; batch_index < batch_count; batch_index++) {
        fb_cdgmm_apply(side, m, n, a + ((long long)batch_index * step_a), lda, x + ((long long)batch_index * step_x),
                       incx, b + ((long long)batch_index * step_b), ldb);
    }
}
FBR_EXPORT void zdgmm_batch(char side, int m, int n, const double _Complex *a, int lda, const double _Complex *x,
                            int incx, double _Complex *b, int ldb, int batch_count) {
    if (batch_count <= 0 || m <= 0 || n <= 0 || !fb_is_valid_side(side)) {
        return;
    }

    int left = fb_is_left_side(side);
    long long step_a = (long long)lda * (long long)n;
    long long step_x = (long long)(left ? m : n) * (long long)fb_abs_int(incx);
    long long step_b = (long long)ldb * (long long)n;

    for (int batch_index = 0; batch_index < batch_count; batch_index++) {
        fb_zdgmm_apply(side, m, n, a + ((long long)batch_index * step_a), lda, x + ((long long)batch_index * step_x),
                       incx, b + ((long long)batch_index * step_b), ldb);
    }
}

FBR_EXPORT void cblas_sdgmm_batch(char side, int m, int n, const float *a, int lda, const float *x, int incx, float *b,
                                  int ldb, int batch_count) {
    sdgmm_batch(side, m, n, a, lda, x, incx, b, ldb, batch_count);
}

FBR_EXPORT void cblas_ddgmm_batch(char side, int m, int n, const double *a, int lda, const double *x, int incx,
                                  double *b, int ldb, int batch_count) {
    ddgmm_batch(side, m, n, a, lda, x, incx, b, ldb, batch_count);
}

FBR_EXPORT void cblas_cdgmm_batch(char side, int m, int n, const float _Complex *a, int lda, const float _Complex *x,
                                  int incx, float _Complex *b, int ldb, int batch_count) {
    cdgmm_batch(side, m, n, a, lda, x, incx, b, ldb, batch_count);
}

FBR_EXPORT void cblas_zdgmm_batch(char side, int m, int n, const double _Complex *a, int lda, const double _Complex *x,
                                  int incx, double _Complex *b, int ldb, int batch_count) {
    zdgmm_batch(side, m, n, a, lda, x, incx, b, ldb, batch_count);
}
FBR_EXPORT void sdgmm_batch_strided(char side, int m, int n, const float *a, int lda, long long stride_a,
                                    const float *x, int incx, long long stride_x, float *b, int ldb, long long stride_b,
                                    int batch_count) {
    if (batch_count <= 0 || m <= 0 || n <= 0 || !fb_is_valid_side(side)) {
        return;
    }

    for (int batch_index = 0; batch_index < batch_count; batch_index++) {
        fb_sdgmm_apply(side, m, n, a + ((long long)batch_index * stride_a), lda, x + ((long long)batch_index * stride_x),
                       incx, b + ((long long)batch_index * stride_b), ldb);
    }
}
FBR_EXPORT void ddgmm_batch_strided(char side, int m, int n, const double *a, int lda, long long stride_a,
                                    const double *x, int incx, long long stride_x, double *b, int ldb,
                                    long long stride_b, int batch_count) {
    if (batch_count <= 0 || m <= 0 || n <= 0 || !fb_is_valid_side(side)) {
        return;
    }

    for (int batch_index = 0; batch_index < batch_count; batch_index++) {
        fb_ddgmm_apply(side, m, n, a + ((long long)batch_index * stride_a), lda, x + ((long long)batch_index * stride_x),
                       incx, b + ((long long)batch_index * stride_b), ldb);
    }
}
FBR_EXPORT void cdgmm_batch_strided(char side, int m, int n, const float _Complex *a, int lda, long long stride_a,
                                    const float _Complex *x, int incx, long long stride_x, float _Complex *b, int ldb,
                                    long long stride_b, int batch_count) {
    if (batch_count <= 0 || m <= 0 || n <= 0 || !fb_is_valid_side(side)) {
        return;
    }

    for (int batch_index = 0; batch_index < batch_count; batch_index++) {
        fb_cdgmm_apply(side, m, n, a + ((long long)batch_index * stride_a), lda, x + ((long long)batch_index * stride_x),
                       incx, b + ((long long)batch_index * stride_b), ldb);
    }
}
FBR_EXPORT void zdgmm_batch_strided(char side, int m, int n, const double _Complex *a, int lda, long long stride_a,
                                    const double _Complex *x, int incx, long long stride_x, double _Complex *b, int ldb,
                                    long long stride_b, int batch_count) {
    if (batch_count <= 0 || m <= 0 || n <= 0 || !fb_is_valid_side(side)) {
        return;
    }

    for (int batch_index = 0; batch_index < batch_count; batch_index++) {
        fb_zdgmm_apply(side, m, n, a + ((long long)batch_index * stride_a), lda, x + ((long long)batch_index * stride_x),
                       incx, b + ((long long)batch_index * stride_b), ldb);
    }
}

FBR_EXPORT void cblas_sdgmm_batch_strided(char side, int m, int n, const float *a, int lda, long long stride_a,
                                          const float *x, int incx, long long stride_x, float *b, int ldb,
                                          long long stride_b, int batch_count) {
    sdgmm_batch_strided(side, m, n, a, lda, stride_a, x, incx, stride_x, b, ldb, stride_b, batch_count);
}

FBR_EXPORT void cblas_ddgmm_batch_strided(char side, int m, int n, const double *a, int lda, long long stride_a,
                                          const double *x, int incx, long long stride_x, double *b, int ldb,
                                          long long stride_b, int batch_count) {
    ddgmm_batch_strided(side, m, n, a, lda, stride_a, x, incx, stride_x, b, ldb, stride_b, batch_count);
}

FBR_EXPORT void cblas_cdgmm_batch_strided(char side, int m, int n, const float _Complex *a, int lda, long long stride_a,
                                          const float _Complex *x, int incx, long long stride_x, float _Complex *b,
                                          int ldb, long long stride_b, int batch_count) {
    cdgmm_batch_strided(side, m, n, a, lda, stride_a, x, incx, stride_x, b, ldb, stride_b, batch_count);
}

FBR_EXPORT void cblas_zdgmm_batch_strided(char side, int m, int n, const double _Complex *a, int lda,
                                          long long stride_a, const double _Complex *x, int incx, long long stride_x,
                                          double _Complex *b, int ldb, long long stride_b, int batch_count) {
    zdgmm_batch_strided(side, m, n, a, lda, stride_a, x, incx, stride_x, b, ldb, stride_b, batch_count);
}
