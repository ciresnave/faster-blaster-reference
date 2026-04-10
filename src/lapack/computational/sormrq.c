#include <blas_reference.h>
#include <stdlib.h>

extern void sorgr2_(int *m, int *n, int *k, float *a, int *lda, const float *tau, float *work, int *info);

LAPACK_KERNEL FBR_EXPORT void sormrq_(char *side, char *trans, int *m, int *n, int *k, float *A, int *lda, float *tau,
                                      float *C, int *ldc, float *work, int *lwork, int *info) {
    float *q;
    float *result;
    float *q_work;
    int is_left;
    int is_notrans;
    int nq;
    int q_info;
    int q_dim;
    int k_val;

    if (!side || !trans || !m || !n || !k || !lda || !ldc || !info) {
        return;
    }

    is_left = (side[0] == 'L' || side[0] == 'l');
    if (!is_left && side[0] != 'R' && side[0] != 'r') {
        *info = -1;
        return;
    }
    is_notrans = (trans[0] == 'N' || trans[0] == 'n');
    if (!is_notrans && trans[0] != 'T' && trans[0] != 't' && trans[0] != 'C' && trans[0] != 'c') {
        *info = -2;
        return;
    }

    *info = 0;
    nq = is_left ? *m : *n;
    if (*m < 0) {
        *info = -3;
        return;
    }
    if (*n < 0) {
        *info = -4;
        return;
    }
    if (*k < 0 || *k > nq) {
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
        work[0] = (float)((nq > 0) ? nq : 1);
        return;
    }
    if (*m == 0 || *n == 0 || *k == 0) {
        return;
    }
    if (!A || !tau || !C) {
        return;
    }

    q_dim = nq;
    k_val = *k;
    q = (float *)malloc((size_t)q_dim * (size_t)q_dim * sizeof(float));
    result = (float *)malloc((size_t)(*m) * (size_t)(*n) * sizeof(float));
    q_work = (float *)malloc((size_t)(q_dim > 0 ? q_dim : 1) * sizeof(float));
    if (!q || !result || !q_work) {
        free(q);
        free(result);
        free(q_work);
        *info = -11;
        return;
    }

    for (int idx = 0; idx < q_dim * q_dim; idx++) {
        q[idx] = 0.0F;
    }
    for (int l = 0; l < *k; l++) {
        int dst_row = q_dim - *k + l;
        for (int col = 0; col < q_dim; col++) {
            q[dst_row + col * q_dim] = A[l + col * *lda];
        }
    }

    sorgr2_(&q_dim, &q_dim, &k_val, q, &q_dim, tau, q_work, &q_info);
    if (q_info != 0) {
        free(q);
        free(result);
        free(q_work);
        *info = q_info;
        return;
    }

    if (is_left) {
        for (int col = 0; col < *n; col++) {
            for (int row = 0; row < *m; row++) {
                float sum = 0.0F;
                for (int inner = 0; inner < nq; inner++) {
                    float q_value = is_notrans ? q[row + inner * q_dim] : q[inner + row * q_dim];
                    sum += q_value * C[inner + col * *ldc];
                }
                result[row + col * *m] = sum;
            }
        }
    } else {
        for (int col = 0; col < *n; col++) {
            for (int row = 0; row < *m; row++) {
                float sum = 0.0F;
                for (int inner = 0; inner < nq; inner++) {
                    float q_value = is_notrans ? q[inner + col * q_dim] : q[col + inner * q_dim];
                    sum += C[row + inner * *ldc] * q_value;
                }
                result[row + col * *m] = sum;
            }
        }
    }

    for (int col = 0; col < *n; col++) {
        for (int row = 0; row < *m; row++) {
            C[row + col * *ldc] = result[row + col * *m];
        }
    }

    free(q);
    free(result);
    free(q_work);
}
