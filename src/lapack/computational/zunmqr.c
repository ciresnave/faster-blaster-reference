/* zunmqr - Apply unitary matrix Q from complex double QR to matrix C */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zunmqr_(const char *side, const char *trans, int *m, int *n, int *k,
    const double _Complex *a, int *lda, const double _Complex *tau,
    double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info)
{
    int is_left = (side[0] == 'L' || side[0] == 'l');
    int is_notrans = (trans[0] == 'N' || trans[0] == 'n');
    *info = 0;
    if (*m < 0) { *info = -3; return; }
    if (*n < 0) { *info = -4; return; }
    if (*k < 0) { *info = -5; return; }
    if (*lwork == -1) { work[0] = (double _Complex)((*m > *n ? *m : *n) * 32); return; }
    if (*m == 0 || *n == 0 || *k == 0) return;

    if (is_left) {
        if (is_notrans) {
            for (int i = 0; i < *k; i++) {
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
            for (int i = *k-1; i >= 0; i--) {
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
            for (int i = *k-1; i >= 0; i--) {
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
            for (int i = 0; i < *k; i++) {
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
