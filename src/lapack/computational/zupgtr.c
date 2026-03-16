#include <blas_reference.h>
#include <math.h>

/*
 * ZUPGTR - Generate the unitary matrix Q from ZHPTRD (packed Hermitian
 * tridiagonalization).  Produces Q = H(1)*H(2)*...*H(n-1) where each
 * H(i) is stored in AP with complex tau.
 */
LAPACK_KERNEL FBR_EXPORT void zupgtr_(char *uplo, int *n, double _Complex *ap,
                                       double _Complex *tau, double _Complex *q,
                                       int *ldq, double _Complex *work, int *info) {
    const int nv    = *n;
    const int ldqv  = *ldq;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    *info = 0;

    /* Initialize Q to identity */
    for (int j = 0; j < nv; j++) {
        for (int i = 0; i < nv; i++) {
            q[(size_t)j * (size_t)ldqv + (size_t)i] =
                (i == j) ? (1.0 + 0.0 * _Complex_I) : (0.0 + 0.0 * _Complex_I);
        }
    }
    if (nv <= 1) return;

    if (upper) {
        /* H(j) for j=0..n-2: reflector in packed col j+1, rows 0..j */
        for (int j = nv - 2; j >= 0; j--) {
            double _Complex tauj = tau[j];
            if (cabs(tauj) == 0.0) continue;
            int col  = j + 1;
            int vlen = j + 1;
            double _Complex *v = ap + (size_t)col * (size_t)(col + 1) / 2;
            double _Complex saved = v[j];
            v[j] = 1.0 + 0.0 * _Complex_I;

            for (int c = 0; c < nv; c++) {
                double _Complex *qcol = q + (size_t)c * (size_t)ldqv;
                double _Complex w = 0.0 + 0.0 * _Complex_I;
                for (int l = 0; l < vlen; l++) w += conj(v[l]) * qcol[l];
                w *= tauj;
                for (int l = 0; l < vlen; l++) qcol[l] -= v[l] * w;
            }
            v[j] = saved;
        }
    } else {
        /* H(i) for i=0..n-2: reflector in packed col i, rows i+1..n-1 */
        size_t base = 0;
        for (int i = 0; i < nv - 1; i++) {
            double _Complex taui = tau[i];
            int vlen = nv - i;
            double _Complex *v = ap + base;
            double _Complex saved = v[0];
            v[0] = 1.0 + 0.0 * _Complex_I;

            if (cabs(taui) != 0.0) {
                for (int c = 0; c < nv; c++) {
                    double _Complex *qcol = q + (size_t)c * (size_t)ldqv + (size_t)i;
                    double _Complex w = 0.0 + 0.0 * _Complex_I;
                    for (int l = 0; l < vlen; l++) w += conj(v[l]) * qcol[l];
                    w *= taui;
                    for (int l = 0; l < vlen; l++) qcol[l] -= v[l] * w;
                }
            }
            v[0] = saved;
            base += (size_t)vlen;
        }
    }
    (void)work;
}
