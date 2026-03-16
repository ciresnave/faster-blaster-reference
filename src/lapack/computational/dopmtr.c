#include <blas_reference.h>
#include <math.h>

/*
 * DOPMTR - Apply the orthogonal matrix Q from DSPTRD to a matrix C.
 * Multiplies C on the left or right by Q or Q^T.
 *
 * This reference implementation builds Q explicitly then multiplies.
 */
extern void dopgtr_(char *uplo, int *n, double *ap, double *tau, double *q,
                    int *ldq, double *work, int *info);

LAPACK_KERNEL FBR_EXPORT void dopmtr_(char *side, char *uplo, char *trans,
                                       int *m, int *n, double *ap, double *tau,
                                       double *c, int *ldc,
                                       double *work, int *info) {
    const int mv   = *m;
    const int nv   = *n;
    const int ldcv = *ldc;
    const int left = (side[0] == 'L' || side[0] == 'l');
    const int nq   = left ? mv : nv;  /* order of Q */
    *info = 0;

    if (mv == 0 || nv == 0) return;

    /* Build Q explicitly */
    double *q    = work;
    double *work2 = work + (size_t)nq * (size_t)nq;
    int ldq = nq;
    dopgtr_(uplo, &nq, ap, tau, q, &ldq, work2, info);
    if (*info != 0) return;

    const int notrans = (trans[0] == 'N' || trans[0] == 'n');

    if (left) {
        /* C := Q*C or Q^T*C */
        for (int j = 0; j < nv; j++) {
            for (int i = 0; i < mv; i++) {
                double sum = 0.0;
                for (int l = 0; l < mv; l++) {
                    double qel = notrans ? q[(size_t)i * (size_t)nq + (size_t)l]
                                        : q[(size_t)l * (size_t)nq + (size_t)i];
                    sum += qel * c[(size_t)j * (size_t)ldcv + (size_t)l];
                }
                work2[(size_t)j * (size_t)mv + (size_t)i] = sum;
            }
        }
        for (int j = 0; j < nv; j++) {
            for (int i = 0; i < mv; i++) {
                c[(size_t)j * (size_t)ldcv + (size_t)i] =
                    work2[(size_t)j * (size_t)mv + (size_t)i];
            }
        }
    } else {
        /* C := C*Q or C*Q^T */
        for (int i = 0; i < mv; i++) {
            for (int j = 0; j < nv; j++) {
                double sum = 0.0;
                for (int l = 0; l < nv; l++) {
                    double qel = notrans ? q[(size_t)l * (size_t)nq + (size_t)j]
                                        : q[(size_t)j * (size_t)nq + (size_t)l];
                    sum += c[(size_t)l * (size_t)ldcv + (size_t)i] * qel;
                }
                work2[(size_t)j * (size_t)mv + (size_t)i] = sum;
            }
        }
        for (int j = 0; j < nv; j++) {
            for (int i = 0; i < mv; i++) {
                c[(size_t)j * (size_t)ldcv + (size_t)i] =
                    work2[(size_t)j * (size_t)mv + (size_t)i];
            }
        }
    }
    (void)nq;
}
