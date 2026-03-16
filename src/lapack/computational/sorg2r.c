#include <blas_reference.h>
#include <math.h>

/* SORG2R - Generate m-by-n matrix Q with orthonormal columns from QR (float). */
LAPACK_KERNEL FBR_EXPORT void sorg2r_(int *m, int *n, int *k,
                                       float *a, int *lda,
                                       float *tau, float *work, int *info) {
    const int mv   = *m;
    const int nv   = *n;
    const int kv   = *k;
    const int ldav = *lda;
    *info = 0;
    if (mv <= 0 || nv <= 0) return;

    /* Initialize columns k..n-1 to unit vectors */
    for (int j = kv; j < nv; j++) {
        float *col = a + (size_t)j * (size_t)ldav;
        for (int i = 0; i < mv; i++) col[i] = 0.0F;
        col[j] = 1.0F;
    }

    /* Apply Householder reflectors in reverse order */
    for (int i = kv - 1; i >= 0; i--) {
        float *col = a + (size_t)i * (size_t)ldav;
        if (i < nv - 1) {
            float saved = col[i];
            col[i] = 1.0F;
            float taui = tau[i];
            /* Apply H(i) to A(i:m-1, i+1:n-1) */
            for (int c = i + 1; c < nv; c++) {
                float *ac = a + (size_t)c * (size_t)ldav;
                float w = 0.0F;
                for (int l = i; l < mv; l++) w += col[l] * ac[l];
                w *= taui;
                for (int l = i; l < mv; l++) ac[l] -= col[l] * w;
            }
            col[i] = saved;
        }
        /* Apply H(i) to col itself: col = (I - tau*v*v^T) * e_i */
        if (tau[i] != 0.0F) {
            float *v = col;
            float saved2 = v[i];
            v[i] = 1.0F;
            float w = 0.0F;
            for (int l = i; l < mv; l++) w += v[l] * v[l];
            w *= tau[i];
            for (int l = i; l < mv; l++) v[l] -= v[l] * w;
            /* restore and set col[i] = 1-tau (= first component of H*e_i) */
            v[i] = 1.0F - tau[i];
            /* zero above */
            for (int l = 0; l < i; l++) col[l] = 0.0F;
            (void)saved2;
        } else {
            for (int l = 0; l < i; l++) col[l] = 0.0F;
            col[i] = 1.0F;
        }
    }
    (void)work;
}
