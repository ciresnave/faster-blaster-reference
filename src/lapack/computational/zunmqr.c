/* zunmqr - Apply unitary matrix Q from complex double QR to matrix C */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zunmqr_(const char *side, const char *trans, int *m, int *n, int *k,
    const double _Complex *a, int *lda, const double _Complex *tau,
    double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info)
{
    int is_left;
    int is_notrans;
    int nq;
    int nw;
    int required_lda;
    int required_ldc;
    int required_lwork;

    *info = 0;

    if (!side || (*side != 'L' && *side != 'l' && *side != 'R' && *side != 'r')) {
        *info = -1;
        return;
    }
    if (!trans || (*trans != 'N' && *trans != 'n' && *trans != 'C' && *trans != 'c')) {
        *info = -2;
        return;
    }

    is_left = (*side == 'L' || *side == 'l');
    is_notrans = (*trans == 'N' || *trans == 'n');
    nq = is_left ? *m : *n;
    nw = is_left ? *n : *m;
    required_lda = (nq > 1) ? nq : 1;
    required_ldc = (*m > 1) ? *m : 1;
    required_lwork = (nw > 1) ? nw : 1;

    if (*m < 0) { *info = -3; return; }
    if (*n < 0) { *info = -4; return; }
    if (*k < 0 || *k > nq) {
        *info = -5;
        return;
    }
    if (*lda < required_lda) {
        *info = -7;
        return;
    }
    if (*ldc < required_ldc) {
        *info = -10;
        return;
    }
    if (*lwork == -1) {
        if (work) {
            work[0] = (double _Complex)required_lwork;
        }
        return;
    }
    if (*lwork < required_lwork) {
        *info = -12;
        return;
    }
    if (*m == 0 || *n == 0 || *k == 0) return;

    if (is_left) {
        if (is_notrans) {
            for (int i = *k - 1; i >= 0; i--) {
                if (cabs(tau[i]) == 0.0) continue;
                for (int j = 0; j < *n; j++) {
                    double _Complex sum = c[i + j * *ldc];
                    for (int l = i+1; l < *m; l++) sum += conj(a[l + i * *lda]) * c[l + j * *ldc];
                    sum *= tau[i];
                    c[i + j * *ldc] -= sum;
                    for (int l = i+1; l < *m; l++) c[l + j * *ldc] -= sum * a[l + i * *lda];
                }
            }
        } else {
            for (int i = 0; i < *k; i++) {
                if (cabs(tau[i]) == 0.0) continue;
                double _Complex tauci = conj(tau[i]);
                for (int j = 0; j < *n; j++) {
                    double _Complex sum = c[i + j * *ldc];
                    for (int l = i+1; l < *m; l++) sum += conj(a[l + i * *lda]) * c[l + j * *ldc];
                    sum *= tauci;
                    c[i + j * *ldc] -= sum;
                    for (int l = i+1; l < *m; l++) c[l + j * *ldc] -= sum * a[l + i * *lda];
                }
            }
        }
    } else {
        if (is_notrans) {
            for (int i = 0; i < *k; i++) {
                if (cabs(tau[i]) == 0.0) continue;
                for (int j = 0; j < *m; j++) {
                    double _Complex sum = c[j + i * *ldc];
                    for (int l = i+1; l < *n; l++) sum += c[j + l * *ldc] * a[l + i * *lda];
                    sum *= tau[i];
                    c[j + i * *ldc] -= sum;
                    for (int l = i+1; l < *n; l++) c[j + l * *ldc] -= sum * conj(a[l + i * *lda]);
                }
            }
        } else {
            for (int i = *k - 1; i >= 0; i--) {
                if (cabs(tau[i]) == 0.0) continue;
                double _Complex tauci = conj(tau[i]);
                for (int j = 0; j < *m; j++) {
                    double _Complex sum = c[j + i * *ldc];
                    for (int l = i+1; l < *n; l++) sum += c[j + l * *ldc] * a[l + i * *lda];
                    sum *= tauci;
                    c[j + i * *ldc] -= sum;
                    for (int l = i+1; l < *n; l++) c[j + l * *ldc] -= sum * conj(a[l + i * *lda]);
                }
            }
        }
    }
}
