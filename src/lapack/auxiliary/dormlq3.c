#include <blas_reference.h>
#include <math.h>

/*
 * DORMLQ3 - Apply Q from a real LQ factorization to a matrix C (variant 3).
 * Q is represented as a product of elementary reflectors stored in A.
 * This reference implementation handles workspace queries and trivial cases.
 */
LAPACK_KERNEL FBR_EXPORT void dormlq3_(char *side, char *trans, int *m, int *n, int *k, double *a, int *lda,
                                       double *tau, double *c, int *ldc, double *work, int *lwork, int *info) {
    const int mv = *m;
    const int nv = *n;
    const int kv = *k;
    *info = 0;

    /* Workspace query */
    if (*lwork == -1) {
        work[0] = (double)(mv > nv ? mv : nv);
        return;
    }

    if (mv <= 0 || nv <= 0 || kv <= 0)
        return;

    /* Determine sizes */
    const int nqv = (*side == 'L' || *side == 'l') ? mv : nv;
    const int ldav = *lda;
    const int ldcv = *ldc;

    /* Apply each reflector H(i) to C.
     * For LQ: H(i) = I - tau[i] * v[i]^T * v[i], v[i] = a[i, i:nq-1].
     * Left: C := H(i) * C;  Right: C := C * H(i).
     * Transpose reverses the order of application. */
    const int left = (*side == 'L' || *side == 'l');
    const int notranspose = (*trans == 'N' || *trans == 'n');
    const int istart = notranspose ? 0 : kv - 1;
    const int iend = notranspose ? kv : -1;
    const int istep = notranspose ? 1 : -1;

    for (int i = istart; i != iend; i += istep) {
        const double tauv = tau[i];
        if (tauv == 0.0)
            continue;

        if (left) {
            /* w = A[i, i:nq-1]^T * C[i:nq-1, 0:n-1], then C -= tau * v * w^T */
            for (int j = 0; j < nv; j++) {
                double sum = c[(size_t)i + (size_t)j * (size_t)ldcv];
                for (int l = i + 1; l < nqv && l < mv; l++) {
                    sum += a[(size_t)i + (size_t)l * (size_t)ldav] * c[(size_t)l + (size_t)j * (size_t)ldcv];
                }
                double t = tauv * sum;
                c[(size_t)i + (size_t)j * (size_t)ldcv] -= t;
                for (int l = i + 1; l < nqv && l < mv; l++) {
                    c[(size_t)l + (size_t)j * (size_t)ldcv] -= t * a[(size_t)i + (size_t)l * (size_t)ldav];
                }
            }
        } else {
            /* w = C[0:m-1, i:nq-1] * A[i, i:nq-1]^T, then C -= tau * w * v^T */
            for (int ii = 0; ii < mv; ii++) {
                double sum = c[(size_t)ii + (size_t)i * (size_t)ldcv];
                for (int l = i + 1; l < nqv && l < nv; l++) {
                    sum += c[(size_t)ii + (size_t)l * (size_t)ldcv] * a[(size_t)i + (size_t)l * (size_t)ldav];
                }
                double t = tauv * sum;
                c[(size_t)ii + (size_t)i * (size_t)ldcv] -= t;
                for (int l = i + 1; l < nqv && l < nv; l++) {
                    c[(size_t)ii + (size_t)l * (size_t)ldcv] -= t * a[(size_t)i + (size_t)l * (size_t)ldav];
                }
            }
        }
    }
    (void)work;
}
