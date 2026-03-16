#include <blas_reference.h>
#include <math.h>

/* SOPGTR - Generate orthogonal Q from packed symmetric tridiagonalization (float). */
LAPACK_KERNEL FBR_EXPORT void sopgtr_(char *uplo, int *n, float *ap,
                                       float *tau, float *q, int *ldq,
                                       float *work, int *info) {
    const int nv    = *n;
    const int ldqv  = *ldq;
    const int upper = (uplo[0] == 'U' || uplo[0] == 'u');
    *info = 0;

    for (int j = 0; j < nv; j++) {
        for (int i = 0; i < nv; i++) {
            q[(size_t)j * (size_t)ldqv + (size_t)i] = (i == j ? 1.0F : 0.0F);
        }
    }
    if (nv <= 1) return;

    if (upper) {
        for (int j = nv - 2; j >= 0; j--) {
            float tauj = tau[j];
            if (tauj == 0.0F) continue;
            int col  = j + 1;
            int vlen = j + 1;
            float *v = ap + (size_t)col * (size_t)(col + 1) / 2;
            float saved = v[j];
            v[j] = 1.0F;
            for (int c = 0; c < nv; c++) {
                float *qcol = q + (size_t)c * (size_t)ldqv;
                float w = 0.0F;
                for (int l = 0; l < vlen; l++) w += v[l] * qcol[l];
                w *= tauj;
                for (int l = 0; l < vlen; l++) qcol[l] -= v[l] * w;
            }
            v[j] = saved;
        }
    } else {
        size_t base = 0;
        for (int i = 0; i < nv - 1; i++) {
            float taui = tau[i];
            int vlen   = nv - i;
            float *v   = ap + base;
            float saved = v[0];
            v[0] = 1.0F;
            if (taui != 0.0F) {
                for (int c = 0; c < nv; c++) {
                    float *qcol = q + (size_t)c * (size_t)ldqv + (size_t)i;
                    float w = 0.0F;
                    for (int l = 0; l < vlen; l++) w += v[l] * qcol[l];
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
