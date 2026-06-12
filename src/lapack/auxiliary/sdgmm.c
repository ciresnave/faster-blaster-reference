/* sdgmm - Diagonal matrix multiplication */
#include <blas_reference.h>

static char fb_sdgmm_normalize_side(char side) {
    if (side >= 'a' && side <= 'z') {
        return (char)(side - ('a' - 'A'));
    }
    return side;
}

static int fb_sdgmm_diag_start(int len, int incx) {
    return (incx > 0) ? 0 : (1 - len) * incx;
}

LAPACK_AUX FBR_EXPORT void sdgmm_(char *side, int *m, int *n, float *a, int *lda,
                          float *x, int *incx, float *b, int *ldb, int *info) {
    int mm;
    int nn;
    int lda_val;
    int incx_val;
    int ldb_val;
    char normalized_side;

    if (!side || !m || !n || !lda || !incx || !ldb || !info) {
        return;
    }

    normalized_side = fb_sdgmm_normalize_side(*side);
    mm = *m;
    nn = *n;
    lda_val = *lda;
    incx_val = *incx;
    ldb_val = *ldb;
    *info = 0;

    if (normalized_side != 'L' && normalized_side != 'R') {
        *info = -1;
        return;
    }
    if (mm < 0) {
        *info = -2;
        return;
    }
    if (nn < 0) {
        *info = -3;
        return;
    }
    if (lda_val < ((mm > 0) ? mm : 1)) {
        *info = -5;
        return;
    }
    if (incx_val == 0) {
        *info = -7;
        return;
    }
    if (ldb_val < ((mm > 0) ? mm : 1)) {
        *info = -9;
        return;
    }
    if (mm == 0 || nn == 0) {
        return;
    }
    if (!a || !x || !b) {
        return;
    }

    if (normalized_side == 'L') {
        int ix0 = fb_sdgmm_diag_start(mm, incx_val);
        for (int j = 0; j < nn; j++) {
            int ix = ix0;
            for (int i = 0; i < mm; i++) {
                b[i + (j * ldb_val)] = x[ix] * a[i + (j * lda_val)];
                ix += incx_val;
            }
        }
    } else {
        int ix = fb_sdgmm_diag_start(nn, incx_val);
        for (int j = 0; j < nn; j++) {
            float diagonal = x[ix];
            for (int i = 0; i < mm; i++) {
                b[i + (j * ldb_val)] = a[i + (j * lda_val)] * diagonal;
            }
            ix += incx_val;
        }
    }
}
