/**
 * @file zdgmm.c
 * @brief ZDGMM - Complex diagonal matrix multiply
 * B := D * A or B := A * D where D is diagonal
 */

#include <blas_reference.h>

static char fb_zdgmm_normalize_side(char side) {
    if (side >= 'a' && side <= 'z') {
        return (char)(side - ('a' - 'A'));
    }
    return side;
}

static int fb_zdgmm_diag_start(int len, int incx) {
    return (incx > 0) ? 0 : (1 - len) * incx;
}

LAPACK_AUX FBR_EXPORT void zdgmm_(char *side, int *m, int *n, double *a, int *lda,
                          double *x, int *incx, double *b, int *ldb) {
    int mm;
    int nn;
    int lda_val;
    int ldb_val;
    int incx_val;
    int left;

    if (!side || !m || !n || !lda || !incx || !ldb) {
        return;
    }

    mm = *m;
    nn = *n;
    lda_val = *lda;
    ldb_val = *ldb;
    incx_val = *incx;
    if (mm <= 0 || nn <= 0 || !a || !x || !b || incx_val == 0) {
        return;
    }

    if (fb_zdgmm_normalize_side(*side) == 'L') {
        left = 1;
    } else if (fb_zdgmm_normalize_side(*side) == 'R') {
        left = 0;
    } else {
        return;
    }

  if (left) {
    // B := D * A (D multiplies from left)
    int ix0 = fb_zdgmm_diag_start(mm, incx_val);
    for (int j = 0; j < nn; j++) {
        int current_ix = ix0;
        for (int i = 0; i < mm; i++) {
            int idx_a = 2 * (i + (j * lda_val));
            int idx_d = 2 * current_ix;
            int idx_b = 2 * (i + (j * ldb_val));

            // Complex multiplication: (d_re + i*d_im) * (a_re + i*a_im)
            double d_re = x[idx_d];
            double d_im = x[idx_d + 1];
            double a_re = a[idx_a];
            double a_im = a[idx_a + 1];

            b[idx_b] = (d_re * a_re) - (d_im * a_im);
            b[idx_b + 1] = (d_re * a_im) + (d_im * a_re);
            current_ix += incx_val;
        }
    }
  } else {
    // B := A * D (D multiplies from right)
    int current_ix = fb_zdgmm_diag_start(nn, incx_val);
    for (int j = 0; j < nn; j++) {
        int idx_d = 2 * current_ix;
        double d_re = x[idx_d];
        double d_im = x[idx_d + 1];

        for (int i = 0; i < mm; i++) {
            int idx_a = 2 * (i + (j * lda_val));
            int idx_b = 2 * (i + (j * ldb_val));

            double a_re = a[idx_a];
            double a_im = a[idx_a + 1];

            b[idx_b] = (a_re * d_re) - (a_im * d_im);
            b[idx_b + 1] = (a_re * d_im) + (a_im * d_re);
        }
        current_ix += incx_val;
    }
  }
}
