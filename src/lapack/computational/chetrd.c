/* chetrd - Reduce complex Hermitian matrix to real symmetric tridiagonal form.
 * Uses Householder reflectors: A = Q * T * Q^H  */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void chetrd_(const char *uplo, int *n, float _Complex *a, int *lda,
    float *d, float *e, float _Complex *tau, float _Complex *work, int *lwork, int *info)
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
        work[0] = (float _Complex)(((nn > 0) ? (nn * 32) : 1));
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
        /* Process columns right to left. Column i: reduce a[0:i, i] */
        for (int i = nn-1; i > 0; i--) {
            int nv = i;  /* length of Householder vector */
            float _Complex alpha_v = a[(i-1) + i*ld];
            clarfg_(&nv, &alpha_v, &a[0 + i*ld], &ione, &tau[i-1]);
            a[(i-1) + i*ld] = alpha_v;
            e[i-1] = crealf(alpha_v);
            d[i] = crealf(a[i + i*ld]);

            if (cabsf(tau[i-1]) > 0.0f) {
                /* Set a[(i-1)+i*ld] = 1 temporarily for the reflector */
                float _Complex save = a[(i-1) + i*ld];
                a[(i-1) + i*ld] = 1.0f;
                float _Complex taui = tau[i-1];

                /* Compute p = tau * A[0:i, 0:i] * v,
                 * where A is Hermitian and v = a[0:i, i] */
                for (int j = 0; j < i; j++) {
                    /* A[j,:] * v: use upper triangle */
                    float _Complex pj = 0.0f;
                    for (int kk = 0; kk < j; kk++)
                        pj += conjf(a[kk + j*ld]) * a[kk + i*ld];
                    for (int kk = j; kk < i; kk++)
                        pj += a[j + kk*ld] * a[kk + i*ld];
                    work[j] = taui * pj;
                }

                /* w = p - (tau/2) * (p^H * v) * v */
                float _Complex half_tau_dot = 0.0f;
                for (int j = 0; j < i; j++) half_tau_dot += conjf(work[j]) * a[j + i*ld];
                half_tau_dot *= taui / 2.0f;
                for (int j = 0; j < i; j++) work[j] -= half_tau_dot * a[j + i*ld];

                /* A[0:i, 0:i] := A - v*w^H - w*v^H */
                for (int kk = 0; kk < i; kk++) {
                    for (int j = kk; j < i; j++) {
                        a[kk + j*ld] -= a[kk + i*ld] * conjf(work[j])
                                      + work[kk] * conjf(a[j + i*ld]);
                    }
                }

                a[(i-1) + i*ld] = save;
            }
        }
        d[0] = crealf(a[0]);
    } else {
        /* Lower triangle: process columns left to right */
        for (int i = 0; i < nn-1; i++) {
            int nv = nn - i - 1;  /* length of subcolumn below diagonal */
            float _Complex alpha_v = a[(i+1) + i*ld];
            clarfg_(&nv, &alpha_v, &a[(i+2) + i*ld], &ione, &tau[i]);
            a[(i+1) + i*ld] = alpha_v;
            e[i] = crealf(alpha_v);
            d[i] = crealf(a[i + i*ld]);

            if (cabsf(tau[i]) > 0.0f) {
                float _Complex save = a[(i+1) + i*ld];
                a[(i+1) + i*ld] = 1.0f;
                float _Complex taui = tau[i];

                /* p = tau * A[i+1:n, i+1:n] * v */
                for (int j = i+1; j < nn; j++) {
                    float _Complex pj = 0.0f;
                    for (int kk = i+1; kk <= j; kk++)
                        pj += a[j + kk*ld] * a[kk + i*ld];
                    for (int kk = j+1; kk < nn; kk++)
                        pj += conjf(a[kk + j*ld]) * a[kk + i*ld];
                    work[j-i-1] = taui * pj;
                }

                float _Complex half_tau_dot = 0.0f;
                for (int j = i+1; j < nn; j++) half_tau_dot += conjf(work[j-i-1]) * a[j + i*ld];
                half_tau_dot *= taui / 2.0f;
                for (int j = i+1; j < nn; j++) work[j-i-1] -= half_tau_dot * a[j + i*ld];

                /* A[i+1:n, i+1:n] -= v*w^H + w*v^H */
                for (int kk = i+1; kk < nn; kk++) {
                    for (int j = i+1; j <= kk; j++) {
                        a[kk + j*ld] -= a[kk + i*ld] * conjf(work[j-i-1])
                                      + work[kk-i-1] * conjf(a[j + i*ld]);
                    }
                }

                a[(i+1) + i*ld] = save;
            }
        }
        d[nn-1] = crealf(a[(nn-1) + (nn-1)*ld]);
    }

    (void)work;
}
