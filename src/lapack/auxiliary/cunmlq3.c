#include <blas_reference.h>

/* CUNMLQ3 - Apply unitary matrix Q from LQ factorization to matrix C.
 * Reflectors stored in rows of A: H(i) = I - tau(i)*v*v^H, v[i:n] in row i. */
LAPACK_KERNEL FBR_EXPORT void cunmlq3_(char *side, char *trans, int *m, int *n, int *k,
    float _Complex *a, int *lda, float _Complex *tau, float _Complex *c, int *ldc,
    float _Complex *work, int *lwork, int *info) {
    *info = 0;
    if (*m == 0 || *n == 0 || *k == 0) return;

    if (*lwork == -1) {
        work[0] = 1.0F + 0.0F * _Complex_I;
        return;
    }

    int is_left = (side[0] == 'L' || side[0] == 'l');
    int is_notrans = (trans[0] == 'N' || trans[0] == 'n');
    int la = *lda, lc = *ldc;
    int nq = is_left ? *m : *n; /* size of rows Q acts on */

    /* LQ reflectors act on rows. H(i) = I - tau[i]*v*v^H,
     * v stored in a[i, i:nq] with a[i,i]=1 (implicit). */
    if (is_left) {
        if (is_notrans) {
            /* Apply Q = H(k)^H...H(1)^H forward (conjugate transpose of stored Q) */
            for (int i = *k-1; i >= 0; i--) {
                if (cabsf(tau[i]) == 0.0f) continue;
                float _Complex taui = conjf(tau[i]);
                for (int j = 0; j < *n; j++) {
                    float _Complex sum = c[i + j*lc];
                    for (int l = i+1; l < *m; l++) sum += a[l + i*la] * c[l + j*lc];
                    sum *= taui;
                    c[i + j*lc] -= sum;
                    for (int l = i+1; l < *m; l++) c[l + j*lc] -= sum * conjf(a[l + i*la]);
                }
            }
        } else {
            for (int i = 0; i < *k; i++) {
                if (cabsf(tau[i]) == 0.0f) continue;
                for (int j = 0; j < *n; j++) {
                    float _Complex sum = c[i + j*lc];
                    for (int l = i+1; l < *m; l++) sum += a[l + i*la] * c[l + j*lc];
                    sum *= tau[i];
                    c[i + j*lc] -= sum;
                    for (int l = i+1; l < *m; l++) c[l + j*lc] -= sum * conjf(a[l + i*la]);
                }
            }
        }
    } else {
        if (is_notrans) {
            for (int i = 0; i < *k; i++) {
                if (cabsf(tau[i]) == 0.0f) continue;
                float _Complex taui = conjf(tau[i]);
                for (int j = 0; j < *m; j++) {
                    float _Complex sum = c[j + i*lc];
                    for (int l = i+1; l < *n; l++) sum += c[j + l*lc] * conjf(a[i + l*la]);
                    sum *= taui;
                    c[j + i*lc] -= sum;
                    for (int l = i+1; l < *n; l++) c[j + l*lc] -= sum * a[i + l*la];
                }
            }
        } else {
            for (int i = *k-1; i >= 0; i--) {
                if (cabsf(tau[i]) == 0.0f) continue;
                for (int j = 0; j < *m; j++) {
                    float _Complex sum = c[j + i*lc];
                    for (int l = i+1; l < *n; l++) sum += c[j + l*lc] * conjf(a[i + l*la]);
                    sum *= tau[i];
                    c[j + i*lc] -= sum;
                    for (int l = i+1; l < *n; l++) c[j + l*lc] -= sum * a[i + l*la];
                }
            }
        }
    }

    (void)nq;
}
