#include <blas_reference.h>
#include <math.h>

/*
 * ZUPMTR - Apply the unitary matrix Q from ZHPTRD to a matrix C.
 * This reference builds Q explicitly via ZUPGTR then multiplies.
 */
extern void zupgtr_(char *uplo, int *n, double _Complex *ap,
                    double _Complex *tau, double _Complex *q,
                    int *ldq, double _Complex *work, int *info);

LAPACK_KERNEL FBR_EXPORT void zupmtr_(char *side, char *uplo, char *trans,
                                       int *m, int *n, double _Complex *ap,
                                       double _Complex *tau,
                                       double _Complex *c, int *ldc,
                                       double _Complex *work, int *info) {
    const int mv    = *m;
    const int nv    = *n;
    const int ldcv  = *ldc;
    const int left  = (side[0] == 'L' || side[0] == 'l');
    const int notrans = (trans[0] == 'N' || trans[0] == 'n');
    const int nq    = left ? mv : nv;
    *info = 0;

    if (mv == 0 || nv == 0) return;

    double _Complex *q     = work;
    double _Complex *work2 = work + (size_t)nq * (size_t)nq;
    int ldq = nq;

    zupgtr_(uplo, &nq, ap, tau, q, &ldq, work2, info);
    if (*info != 0) return;

    /* Multiply: store result in work2 first */
    if (left) {
        for (int j = 0; j < nv; j++) {
            for (int i = 0; i < mv; i++) {
                double _Complex sum = 0.0 + 0.0 * _Complex_I;
                for (int l = 0; l < mv; l++) {
                    double _Complex qel = notrans ?
                        q[(size_t)i * (size_t)nq + (size_t)l] :
                        conj(q[(size_t)l * (size_t)nq + (size_t)i]);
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
        for (int i = 0; i < mv; i++) {
            for (int j = 0; j < nv; j++) {
                double _Complex sum = 0.0 + 0.0 * _Complex_I;
                for (int l = 0; l < nv; l++) {
                    double _Complex qel = notrans ?
                        q[(size_t)l * (size_t)nq + (size_t)j] :
                        conj(q[(size_t)j * (size_t)nq + (size_t)l]);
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
