/* zhetrd - Reduce complex double Hermitian matrix to real symmetric tridiagonal form.
 * Uses Householder reflectors: A = Q * T * Q^H  */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zhetrd_(const char *uplo, int *n, double _Complex *a, int *lda,
    double *d, double *e, double _Complex *tau, double _Complex *work, int *lwork, int *info)
{
    int ld;
    int min_lwork;
    int nn = *n;

    *info = 0;
    if (!uplo || (uplo[0] != 'U' && uplo[0] != 'u' && uplo[0] != 'L' && uplo[0] != 'l')) {
        *info = -1;
        return;
    }
    if (nn < 0) { *info = -2; return; }
    ld = *lda;
    if (ld < ((nn > 0) ? nn : 1)) {
        *info = -4;
        return;
    }
    if (*lwork == -1) {
        work[0] = (double _Complex)(((nn > 0) ? (nn * 32) : 1));
        return;
    }
    min_lwork = (nn > 1) ? nn : 1;
    if (*lwork < min_lwork) {
        *info = -9;
        return;
    }
    if (nn <= 0) return;

    int is_upper = (uplo[0] == 'U' || uplo[0] == 'u');
    int ione = 1;

    if (is_upper) {
        for (int i = nn-1; i > 0; i--) {
            int nv = i;
            double _Complex alpha_v = a[(i-1) + i*ld];
            zlarfg_(&nv, &alpha_v, &a[0 + i*ld], &ione, &tau[i-1]);
            a[(i-1) + i*ld] = alpha_v;
            e[i-1] = creal(alpha_v);
            d[i] = creal(a[i + i*ld]);

            if (cabs(tau[i-1]) > 0.0) {
                double _Complex save = a[(i-1) + i*ld];
                a[(i-1) + i*ld] = 1.0;
                double _Complex taui = tau[i-1];

                for (int j = 0; j < i; j++) {
                    double _Complex pj = 0.0;
                    for (int kk = 0; kk < j; kk++)
                        pj += conj(a[kk + j*ld]) * a[kk + i*ld];
                    for (int kk = j; kk < i; kk++)
                        pj += a[j + kk*ld] * a[kk + i*ld];
                    work[j] = taui * pj;
                }

                double _Complex half_tau_dot = 0.0;
                for (int j = 0; j < i; j++) half_tau_dot += conj(work[j]) * a[j + i*ld];
                half_tau_dot *= taui / 2.0;
                for (int j = 0; j < i; j++) work[j] -= half_tau_dot * a[j + i*ld];

                for (int kk = 0; kk < i; kk++) {
                    for (int j = kk; j < i; j++) {
                        a[kk + j*ld] -= a[kk + i*ld] * conj(work[j])
                                      + work[kk] * conj(a[j + i*ld]);
                    }
                }

                a[(i-1) + i*ld] = save;
            }
        }
        d[0] = creal(a[0]);
    } else {
        for (int i = 0; i < nn-1; i++) {
            int nv = nn - i - 1;
            double _Complex alpha_v = a[(i+1) + i*ld];
            zlarfg_(&nv, &alpha_v, &a[(i+2) + i*ld], &ione, &tau[i]);
            a[(i+1) + i*ld] = alpha_v;
            e[i] = creal(alpha_v);
            d[i] = creal(a[i + i*ld]);

            if (cabs(tau[i]) > 0.0) {
                double _Complex save = a[(i+1) + i*ld];
                a[(i+1) + i*ld] = 1.0;
                double _Complex taui = tau[i];

                for (int j = i+1; j < nn; j++) {
                    double _Complex pj = 0.0;
                    for (int kk = i+1; kk <= j; kk++)
                        pj += a[j + kk*ld] * a[kk + i*ld];
                    for (int kk = j+1; kk < nn; kk++)
                        pj += conj(a[kk + j*ld]) * a[kk + i*ld];
                    work[j-i-1] = taui * pj;
                }

                double _Complex half_tau_dot = 0.0;
                for (int j = i+1; j < nn; j++) half_tau_dot += conj(work[j-i-1]) * a[j + i*ld];
                half_tau_dot *= taui / 2.0;
                for (int j = i+1; j < nn; j++) work[j-i-1] -= half_tau_dot * a[j + i*ld];

                for (int kk = i+1; kk < nn; kk++) {
                    for (int j = i+1; j <= kk; j++) {
                        a[kk + j*ld] -= a[kk + i*ld] * conj(work[j-i-1])
                                      + work[kk-i-1] * conj(a[j + i*ld]);
                    }
                }

                a[(i+1) + i*ld] = save;
            }
        }
        d[nn-1] = creal(a[(nn-1) + (nn-1)*ld]);
    }

    (void)work;
}
