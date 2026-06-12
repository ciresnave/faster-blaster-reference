/* zgebrd - Reduce complex double matrix to bidiagonal form:
 * A = Q * B * P^H, B is real bidiagonal. */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zgebrd_(int *m, int *n, double _Complex *a, int *lda,
    double *d, double *e, double _Complex *tauq, double _Complex *taup,
    double _Complex *work, int *lwork, int *info)
{
    int mm = *m, nn = *n, la = *lda;
    *info = 0;
    if (mm < 0) { *info = -1; return; }
    if (nn < 0) { *info = -2; return; }
    if (la < (mm > 1 ? mm : 1)) { *info = -4; return; }
    if (*lwork == -1) { work[0] = 1.0; return; }
    if (*lwork < 1) { *info = -10; return; }

    int minmn = mm < nn ? mm : nn;
    if (minmn == 0) return;

    int ione = 1;
    for (int i = 0; i < minmn; i++) {
        if (i < mm - 1) {
            int nv = mm - i;
            double _Complex alpha = a[i + i*la];
            zlarfg_(&nv, &alpha, &a[(i+1) + i*la], &ione, &tauq[i]);
            d[i] = creal(alpha);
            a[i + i*la] = 1.0;
            for (int j = i+1; j < nn; j++) {
                double _Complex gamma = 0.0;
                for (int r = i; r < mm; r++) gamma += conj(a[r + i*la]) * a[r + j*la];
                gamma *= tauq[i];
                for (int r = i; r < mm; r++) a[r + j*la] -= gamma * a[r + i*la];
            }
            a[i + i*la] = (double _Complex)d[i];
        } else {
            d[i] = cabs(a[i + i * la]); /* use modulus, not real part, for complex pivot */
            if (d[i] > 0.0) {
                double mag = d[i];
                double _Complex phase = conj(a[i + i * la]) / mag;
                if (cabs(phase - 1.0) > 0.0) {
                    tauq[i] = 1.0 - phase;
                    a[i + i * la] = (double _Complex)mag;
                } else {
                    tauq[i] = 0.0;
                }
            } else {
                tauq[i] = 0.0;
            }
        }

        if (i < nn - 1) {
            int nh = nn - i - 1;
            double _Complex alpha_r = a[i + (i+1)*la];
            zlarfg_(&nh, &alpha_r, &a[i + (i+2)*la], &la, &taup[i]);
            e[i] = creal(alpha_r);
            a[i + (i+1)*la] = 1.0;
            for (int r = i+1; r < mm; r++) {
                double _Complex gamma = 0.0;
                for (int j = i+1; j < nn; j++) gamma += a[r + j*la] * conj(a[i + j*la]);
                gamma *= taup[i];
                for (int j = i+1; j < nn; j++) a[r + j*la] -= gamma * conj(a[i + j*la]);
            }
            a[i + (i+1)*la] = (double _Complex)e[i];
        } else {
            taup[i] = 0.0;
        }
    }

    (void)work; (void)lwork;
}
