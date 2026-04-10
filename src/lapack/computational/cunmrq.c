#include <blas_reference.h>

#include <stdlib.h>

extern void cungr2_(int *m, int *n, int *k, float _Complex *a, int *lda, const float _Complex *tau,
                    float _Complex *work, int *info);

/* CUNMRQ - Multiply by unitary matrix from factorization. */
LAPACK_KERNEL FBR_EXPORT void cunmrq_(char *side, char *trans, int *m, int *n, int *k, float _Complex *a, int *lda,
                                      float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work,
                                      int *lwork, int *info) {
    float _Complex *q;
    float _Complex *result;
    float _Complex *q_work;
    int is_left;
    int is_notrans;
    int nq;
    int q_dim;
    int q_info;
    int k_val;

    if (!side || !trans || !m || !n || !k || !lda || !ldc || !info)
        return;

    is_left = (*side == 'L' || *side == 'l');
    if (!is_left && *side != 'R' && *side != 'r') {
        *info = -1;
        return;
    }
    is_notrans = (*trans == 'N' || *trans == 'n');
    if (!is_notrans && *trans != 'C' && *trans != 'c' && *trans != 'T' && *trans != 't') {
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
        work[0] = (float)((nq > 0) ? nq : 1) + 0.0F * _Complex_I;
        return;
    }
    if (*m == 0 || *n == 0 || *k == 0) {
        return;
    }
    if (!a || !tau || !c) {
        return;
    }

    q_dim = nq;
    k_val = *k;
    q = (float _Complex *)malloc((size_t)q_dim * (size_t)q_dim * sizeof(float _Complex));
    result = (float _Complex *)malloc((size_t)(*m) * (size_t)(*n) * sizeof(float _Complex));
    q_work = (float _Complex *)malloc((size_t)(q_dim > 0 ? q_dim : 1) * sizeof(float _Complex));
    if (!q || !result || !q_work) {
        free(q);
        free(result);
        free(q_work);
        *info = -11;
        return;
    }

    for (int idx = 0; idx < q_dim * q_dim; idx++) {
        q[idx] = 0.0F + 0.0F * _Complex_I;
    }
    for (int l = 0; l < *k; l++) {
        int dst_row = q_dim - *k + l;
        for (int col = 0; col < q_dim; col++) {
            q[dst_row + col * q_dim] = a[l + col * *lda];
        }
    }

    cungr2_(&q_dim, &q_dim, &k_val, q, &q_dim, tau, q_work, &q_info);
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
                float _Complex sum = 0.0F + 0.0F * _Complex_I;
                for (int inner = 0; inner < nq; inner++) {
                    float _Complex q_value = is_notrans ? q[row + inner * q_dim] : conjf(q[inner + row * q_dim]);
                    sum += q_value * c[inner + col * *ldc];
                }
                result[row + col * *m] = sum;
            }
        }
    } else {
        for (int col = 0; col < *n; col++) {
            for (int row = 0; row < *m; row++) {
                float _Complex sum = 0.0F + 0.0F * _Complex_I;
                for (int inner = 0; inner < nq; inner++) {
                    float _Complex q_value = is_notrans ? q[inner + col * q_dim] : conjf(q[col + inner * q_dim]);
                    sum += c[row + inner * *ldc] * q_value;
                }
                result[row + col * *m] = sum;
            }
        }
    }

    for (int col = 0; col < *n; col++) {
        for (int row = 0; row < *m; row++) {
            c[row + col * *ldc] = result[row + col * *m];
        }
    }

    free(q);
    free(result);
    free(q_work);
}
