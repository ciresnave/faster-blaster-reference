/* cdgmm - Diagonal matrix multiply
 * side='L': C[i,j] = X[i] * A[i,j]
 * side='R': C[i,j] = A[i,j] * X[j] */
#include <blas_reference.h>

static char fb_cdgmm_normalize_side(char side) {
    if (side >= 'a' && side <= 'z') {
        return (char)(side - ('a' - 'A'));
    }
    return side;
}

static int fb_cdgmm_diag_start(int len, int incx) {
    return (incx > 0) ? 0 : (1 - len) * incx;
}

LAPACK_AUX FBR_EXPORT void cdgmm_(char *side, int *m, int *n,
    float _Complex *a, int *lda,
    float _Complex *x, int *incx,
    float _Complex *c, int *ldc) {
    int mm;
    int nn;
    int la;
    int lc;
    int ix;
    char normalized_side;

    if (!side || !m || !n || !lda || !incx || !ldc) {
        return;
    }

    mm = *m;
    nn = *n;
    la = *lda;
    lc = *ldc;
    ix = *incx;
    normalized_side = fb_cdgmm_normalize_side(*side);

    if (mm <= 0 || nn <= 0 || !a || !x || !c || ix == 0) {
        return;
    }
    if (normalized_side == 'L') {
        int ix0 = fb_cdgmm_diag_start(mm, ix);
        for (int j = 0; j < nn; j++) {
            int current_ix = ix0;
            for (int i = 0; i < mm; i++) {
                c[i + (j * lc)] = x[current_ix] * a[i + (j * la)];
                current_ix += ix;
            }
        }
    } else if (normalized_side == 'R') {
        int current_ix = fb_cdgmm_diag_start(nn, ix);
        for (int j = 0; j < nn; j++) {
            float _Complex diagonal = x[current_ix];
            for (int i = 0; i < mm; i++) {
                c[i + (j * lc)] = a[i + (j * la)] * diagonal;
            }
            current_ix += ix;
        }
    }
}

