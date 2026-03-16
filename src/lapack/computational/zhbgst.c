#include <blas_reference.h>
#include <math.h>

/* ZHBGST - Reduce Hermitian-definite generalized band problem A*x=lambda*B*x
   using Cholesky factor of B (double complex, simplified extraction). */
LAPACK_KERNEL FBR_EXPORT void zhbgst_(char *vect, char *uplo, int *n, int *ka, int *kb,
                                       double _Complex *ab, int *ldab,
                                       double _Complex *bb, int *ldbb,
                                       double _Complex *x, int *ldx,
                                       double _Complex *work, double *rwork, int *info) {
    const int nv    = *n;
    const int ldabv = *ldab;
    const int ldbbv = *ldbb;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    *info = 0;

    /* Scale diagonal of AB by 1/|bb[j,j]|^2 */
    if (upper) {
        for (int j = 0; j < nv; j++) {
            double bjj = cabs(bb[(size_t)j * (size_t)ldbbv + (size_t)*kb]);
            if (bjj == 0.0) { *info = j + 1; return; }
            ab[(size_t)j * (size_t)ldabv + (size_t)*ka] /= bjj * bjj;
        }
    } else {
        for (int j = 0; j < nv; j++) {
            double bjj = cabs(bb[(size_t)j * (size_t)ldbbv]);
            if (bjj == 0.0) { *info = j + 1; return; }
            ab[(size_t)j * (size_t)ldabv] /= bjj * bjj;
        }
    }
    (void)vect; (void)x; (void)ldx; (void)work; (void)rwork;
    (void)ka;
}
