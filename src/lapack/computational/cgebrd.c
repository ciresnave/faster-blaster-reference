/* cgebrd - Reduce complex single matrix to bidiagonal form:
 * A = Q * B * P^H, B is real bidiagonal. */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void cgebrd_(int *m, int *n, float _Complex *a, int *lda,
    float *d, float *e, float _Complex *tauq, float _Complex *taup,
    float _Complex *work, int *lwork, int *info)
{
    int mm = *m, nn = *n, la = *lda;
    *info = 0;
    if (mm < 0) { *info = -1; return; }
    if (nn < 0) { *info = -2; return; }
    if (la < (mm > 1 ? mm : 1)) { *info = -4; return; }
    if (*lwork == -1) { work[0] = 1.0f; return; }
    if (*lwork < 1) { *info = -10; return; }

    int minmn = mm < nn ? mm : nn;
    if (minmn == 0) return;

    int ione = 1;
    for (int i = 0; i < minmn; i++) {
        /* column reduction: eliminate A[i+1:m, i] */
        if (i < mm - 1) {
            int nv = mm - i;
            float _Complex alpha = a[i + i*la];
            clarfg_(&nv, &alpha, &a[(i+1) + i*la], &ione, &tauq[i]);
            d[i] = crealf(alpha);
            a[i + i*la] = 1.0f;
            /* apply H(i) from left to A[i:m, i+1:n] */
            for (int j = i+1; j < nn; j++) {
                float _Complex gamma = 0.0f;
                for (int r = i; r < mm; r++) gamma += conjf(a[r + i*la]) * a[r + j*la];
                gamma *= tauq[i];
                for (int r = i; r < mm; r++) a[r + j*la] -= gamma * a[r + i*la];
            }
            a[i + i*la] = (float _Complex)d[i];
        } else {
            d[i] = cabsf(a[i + i * la]); /* use modulus, not real part, for complex pivot */
            if (d[i] > 0.0f) {
                float mag = d[i];
                float _Complex phase = conjf(a[i + i * la]) / mag;
                if (cabsf(phase - 1.0f) > 0.0f) {
                    /* Rotate to make element real and nonnegative. */
                    tauq[i] = 1.0f - phase;
                    a[i + i * la] = (float _Complex)mag;
                } else {
                    tauq[i] = 0.0f;
                }
            } else {
                tauq[i] = 0.0f;
            }
        }

        /* row reduction: eliminate A[i, i+2:n] */
        if (i < nn - 1) {
            int nh = nn - i - 1;
            float _Complex alpha_r = a[i + (i+1)*la];
            clarfg_(&nh, &alpha_r, &a[i + (i+2)*la], &la, &taup[i]);
            e[i] = crealf(alpha_r);
            a[i + (i+1)*la] = 1.0f;
            /* apply G(i) from right to A[i+1:m, i+1:n] */
            for (int r = i+1; r < mm; r++) {
                float _Complex gamma = 0.0f;
                for (int j = i+1; j < nn; j++) gamma += a[r + j*la] * conjf(a[i + j*la]);
                gamma *= taup[i];
                for (int j = i+1; j < nn; j++) a[r + j*la] -= gamma * conjf(a[i + j*la]);
            }
            a[i + (i+1)*la] = (float _Complex)e[i];
        } else {
            taup[i] = 0.0f;
        }
    }

    (void)work; (void)lwork;
}
