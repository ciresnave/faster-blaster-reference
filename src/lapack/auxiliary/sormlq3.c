#include <blas_reference.h>
#include <math.h>

/*
 * SORMLQ3 - Apply Q from a real LQ factorization to a matrix C (variant 3,
 * single precision). Q is represented as a product of elementary reflectors
 * stored in A (from SGELQF or similar).
 */
LAPACK_KERNEL FBR_EXPORT void sormlq3_(char *side, char *trans, int *m, int *n, int *k, float *a, int *lda, float *tau,
                                       float *c, int *ldc, float *work, int *lwork, int *info) {
    const int mv = *m;
    const int nv = *n;
    const int kv = *k;
    *info = 0;

    /* Workspace query */
    if (*lwork == -1) {
        work[0] = (float)(mv > nv ? mv : nv);
        return;
    }

    if (mv <= 0 || nv <= 0 || kv <= 0)
        return;

    const int nqv = (*side == 'L' || *side == 'l') ? mv : nv;
    const int ldav = *lda;
    const int ldcv = *ldc;

    const int left = (*side == 'L' || *side == 'l');
    const int notransp = (*trans == 'N' || *trans == 'n');
    const int istart = notransp ? 0 : kv - 1;
    const int iend = notransp ? kv : -1;
    const int istep = notransp ? 1 : -1;

    for (int i = istart; i != iend; i += istep) {
        const float tauv = tau[i];
        if (tauv == 0.0F)
            continue;

        if (left) {
            for (int j = 0; j < nv; j++) {
                float sum = c[(size_t)i + (size_t)j * (size_t)ldcv];
                for (int l = i + 1; l < nqv && l < mv; l++) {
                    sum += a[(size_t)i + (size_t)l * (size_t)ldav] * c[(size_t)l + (size_t)j * (size_t)ldcv];
                }
                float t = tauv * sum;
                c[(size_t)i + (size_t)j * (size_t)ldcv] -= t;
                for (int l = i + 1; l < nqv && l < mv; l++) {
                    c[(size_t)l + (size_t)j * (size_t)ldcv] -= t * a[(size_t)i + (size_t)l * (size_t)ldav];
                }
            }
        } else {
            for (int ii = 0; ii < mv; ii++) {
                float sum = c[(size_t)ii + (size_t)i * (size_t)ldcv];
                for (int l = i + 1; l < nqv && l < nv; l++) {
                    sum += c[(size_t)ii + (size_t)l * (size_t)ldcv] * a[(size_t)i + (size_t)l * (size_t)ldav];
                }
                float t = tauv * sum;
                c[(size_t)ii + (size_t)i * (size_t)ldcv] -= t;
                for (int l = i + 1; l < nqv && l < nv; l++) {
                    c[(size_t)ii + (size_t)l * (size_t)ldcv] -= t * a[(size_t)i + (size_t)l * (size_t)ldav];
                }
            }
        }
    }
    (void)work;
}
