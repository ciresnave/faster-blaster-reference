#include <blas_reference.h>
/* ZUNMLQ - Multiply by unitary matrix from factorization. */
LAPACK_KERNEL FBR_EXPORT void zunmlq_(char *side, char *trans, int *m, int *n, int *k,
    const double _Complex *a, int *lda, const double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info) {
    int is_left;
    int is_notrans;
    int nq;
    int start;
    int stop;
    int step;

    if (!side || !trans || !m || !n || !k || !a || !lda || !tau || !c || !ldc || !info)
        return;
    *info = 0;
    if (*m < 0 || *n < 0 || *k < 0) {
        *info = -3;
        return;
    }

    is_left = (*side == 'L' || *side == 'l');
    is_notrans = (*trans == 'N' || *trans == 'n');
    nq = is_left ? *m : *n;
    if (*k > nq) {
        *info = -5;
        return;
    }
    if (*lda < ((*k > 0) ? *k : 1)) {
        *info = -7;
        return;
    }
    if (*ldc < ((*m > 0) ? *m : 1)) {
        *info = -10;
        return;
    }
    if (work && lwork && *lwork == -1) {
        work[0] = (1.0 + 0.0 * _Complex_I);
        return;
    }

    start = (is_left == is_notrans) ? (*k - 1) : 0;
    stop = (is_left == is_notrans) ? -1 : *k;
    step = (is_left == is_notrans) ? -1 : 1;
    for (int l = start; l != stop; l += step) {
        double _Complex tau_l = is_notrans ? tau[l] : conj(tau[l]);
        if (tau_l == (0.0 + 0.0 * _Complex_I)) {
            continue;
        }
        if (is_left) {
            for (int j = 0; j < *n; j++) {
                double _Complex dot = c[l + j * *ldc];
                for (int row = l + 1; row < *m; row++) {
                    dot += a[l + row * *lda] * c[row + j * *ldc];
                }
                dot *= tau_l;
                c[l + j * *ldc] -= dot;
                for (int row = l + 1; row < *m; row++) {
                    c[row + j * *ldc] -= conj(a[l + row * *lda]) * dot;
                }
            }
        } else {
            for (int row = 0; row < *m; row++) {
                double _Complex dot = c[row + l * *ldc];
                for (int j = l + 1; j < *n; j++) {
                    dot += c[row + j * *ldc] * conj(a[l + j * *lda]);
                }
                dot *= tau_l;
                c[row + l * *ldc] -= dot;
                for (int j = l + 1; j < *n; j++) {
                    c[row + j * *ldc] -= dot * a[l + j * *lda];
                }
            }
        }
    }
}
