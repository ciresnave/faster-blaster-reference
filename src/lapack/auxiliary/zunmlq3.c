#include <blas_reference.h>
#include <math.h>

/*
 * ZUNMLQ3 - Apply Q from a complex LQ factorization to a matrix C (variant 3,
 * double complex precision). Q is the product of elementary reflectors from
 * ZGELQF or similar.
 */
LAPACK_KERNEL FBR_EXPORT void zunmlq3_(char *side, char *trans, int *m, int *n, int *k, double _Complex *a, int *lda,
                                       double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work,
                                       int *lwork, int *info) {
    const int mv = *m;
    const int nv = *n;
    const int kv = *k;
    *info = 0;

    /* Workspace query */
    if (*lwork == -1) {
        work[0] = (double _Complex)(mv > nv ? mv : nv);
        return;
    }

    if (mv <= 0 || nv <= 0 || kv <= 0)
        return;

    const int nqv = (*side == 'L' || *side == 'l') ? mv : nv;
    const int ldav = *lda;
    const int ldcv = *ldc;

    /* For LQ: H(i) = I - tau[i] * v[i]^H * v[i] (conjugate Householder).
     * Transpose/conj-transpose reverses application order. */
    const int left = (*side == 'L' || *side == 'l');
    const int notransp = (*trans == 'N' || *trans == 'n');
    const int istart = notransp ? 0 : kv - 1;
    const int iend = notransp ? kv : -1;
    const int istep = notransp ? 1 : -1;

    for (int i = istart; i != iend; i += istep) {
        const double _Complex tauv = tau[i];
        if (cabs(tauv) == 0.0)
            continue;

        if (left) {
            for (int j = 0; j < nv; j++) {
                double _Complex sum = c[(size_t)i + (size_t)j * (size_t)ldcv];
                for (int l = i + 1; l < nqv && l < mv; l++) {
                    sum += conj(a[(size_t)i + (size_t)l * (size_t)ldav]) * c[(size_t)l + (size_t)j * (size_t)ldcv];
                }
                double _Complex t = tauv * sum;
                c[(size_t)i + (size_t)j * (size_t)ldcv] -= t;
                for (int l = i + 1; l < nqv && l < mv; l++) {
                    c[(size_t)l + (size_t)j * (size_t)ldcv] -= t * a[(size_t)i + (size_t)l * (size_t)ldav];
                }
            }
        } else {
            for (int ii = 0; ii < mv; ii++) {
                double _Complex sum = c[(size_t)ii + (size_t)i * (size_t)ldcv];
                for (int l = i + 1; l < nqv && l < nv; l++) {
                    sum += c[(size_t)ii + (size_t)l * (size_t)ldcv] * conj(a[(size_t)i + (size_t)l * (size_t)ldav]);
                }
                double _Complex t = tauv * sum;
                c[(size_t)ii + (size_t)i * (size_t)ldcv] -= t;
                for (int l = i + 1; l < nqv && l < nv; l++) {
                    c[(size_t)ii + (size_t)l * (size_t)ldcv] -= t * a[(size_t)i + (size_t)l * (size_t)ldav];
                }
            }
        }
    }
    (void)work;
}
