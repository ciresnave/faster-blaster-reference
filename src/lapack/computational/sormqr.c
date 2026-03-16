/* sormqr - Apply orthogonal matrix Q from QR factorization to matrix C (single precision) */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void sormqr_(char *side, char *trans, int *m, int *n, int *k,
             float *a, int *lda, float *tau, float *c, int *ldc,
             float *work, int *lwork, int *info) {
    int nw, i, j, l;
    float sum;
    int is_left = (side[0] == 'L' || side[0] == 'l');
    int is_notrans = (trans[0] == 'N' || trans[0] == 'n');
    *info = 0;

    if (*m < 0) { *info = -3; return; }
    if (*n < 0) { *info = -4; return; }
    if (*k < 0 || *k > (is_left ? *m : *n)) { *info = -5; return; }
    if (*lda < (*m > 1 ? *m : 1)) { *info = -7; return; }
    if (*ldc < (*m > 1 ? *m : 1)) { *info = -10; return; }

    nw = is_left ? *n : *m;
    if (*lwork == -1) { work[0] = (float)(nw * 32); return; }
    if (*lwork < nw) { *info = -12; return; }
    if (*m == 0 || *n == 0 || *k == 0) return;

    if (is_left) {
        if (is_notrans) {
            for (i = 0; i < *k; i++) {
                if (tau[i] == 0.0f) continue;
                for (j = 0; j < *n; j++) {
                    sum = c[i + j * *ldc];
                    for (l = i+1; l < *m; l++) sum += a[l + i * *lda] * c[l + j * *ldc];
                    sum *= tau[i];
                    c[i + j * *ldc] -= sum;
                    for (l = i+1; l < *m; l++) c[l + j * *ldc] -= sum * a[l + i * *lda];
                }
            }
        } else {
            for (i = *k-1; i >= 0; i--) {
                if (tau[i] == 0.0f) continue;
                for (j = 0; j < *n; j++) {
                    sum = c[i + j * *ldc];
                    for (l = i+1; l < *m; l++) sum += a[l + i * *lda] * c[l + j * *ldc];
                    sum *= tau[i];
                    c[i + j * *ldc] -= sum;
                    for (l = i+1; l < *m; l++) c[l + j * *ldc] -= sum * a[l + i * *lda];
                }
            }
        }
    } else {
        if (is_notrans) {
            for (i = *k-1; i >= 0; i--) {
                if (tau[i] == 0.0f) continue;
                for (j = 0; j < *m; j++) {
                    sum = c[j + i * *ldc];
                    for (l = i+1; l < *n; l++) sum += c[j + l * *ldc] * a[l + i * *lda];
                    sum *= tau[i];
                    c[j + i * *ldc] -= sum;
                    for (l = i+1; l < *n; l++) c[j + l * *ldc] -= sum * a[l + i * *lda];
                }
            }
        } else {
            for (i = 0; i < *k; i++) {
                if (tau[i] == 0.0f) continue;
                for (j = 0; j < *m; j++) {
                    sum = c[j + i * *ldc];
                    for (l = i+1; l < *n; l++) sum += c[j + l * *ldc] * a[l + i * *lda];
                    sum *= tau[i];
                    c[j + i * *ldc] -= sum;
                    for (l = i+1; l < *n; l++) c[j + l * *ldc] -= sum * a[l + i * *lda];
                }
            }
        }
    }
}

