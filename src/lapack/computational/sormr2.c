#include <blas_reference.h>
#include <math.h>

/* SORMR2 - Apply k elementary RQ reflectors to C (float, unblocked). */
LAPACK_KERNEL FBR_EXPORT void sormr2_(char *side, char *trans, int *m, int *n, int *k,
                                       float *a, int *lda, float *tau,
                                       float *c, int *ldc, float *work, int *info) {
    const int mv   = *m;
    const int nv   = *n;
    const int kv   = *k;
    const int ldav = *lda;
    const int ldcv = *ldc;
    *info = 0;
    const int left   = (side[0]  == 'L' || side[0]  == 'l');
    const int notran = (trans[0] == 'N' || trans[0] == 'n');

    /* nq = order of Q, nw = other dimension of C affected */
    const int nq = left ? mv : nv;
    (void)nq;

    /* Determine loop direction */
    int istart = notran ? kv - 1 : 0;
    int iend   = notran ? -1     : kv;
    int istep  = notran ? -1     : 1;

    for (int i = istart; i != iend; i += istep) {
        /* v = a[i, 0..nq-1], implicit unit 1 at position nq-k+i */
        int nqki = nq - kv + i;
        float taui = tau[i];
        if (taui == 0.0F) continue;

        if (left) {
            /* C := H(i+1) * C  via rows 0..nqki of C */
            /* w = C(0:nqki, j)^T * v */
            for (int j = 0; j < nv; j++) {
                float w = 0.0F;
                for (int l = 0; l < nqki; l++)
                    w += a[(size_t)i * (size_t)ldav + (size_t)l]
                         * c[(size_t)j * (size_t)ldcv + (size_t)l];
                /* implicit 1 */
                w += c[(size_t)j * (size_t)ldcv + (size_t)nqki];
                w *= taui;
                for (int l = 0; l < nqki; l++)
                    c[(size_t)j * (size_t)ldcv + (size_t)l] -=
                        a[(size_t)i * (size_t)ldav + (size_t)l] * w;
                c[(size_t)j * (size_t)ldcv + (size_t)nqki] -= w;
            }
        } else {
            /* C := C * H(i+1) via cols 0..nqki */
            for (int l = 0; l < mv; l++) {
                float w = 0.0F;
                for (int jj = 0; jj < nqki; jj++)
                    w += c[(size_t)jj * (size_t)ldcv + (size_t)l]
                         * a[(size_t)i * (size_t)ldav + (size_t)jj];
                w += c[(size_t)nqki * (size_t)ldcv + (size_t)l];
                w *= taui;
                for (int jj = 0; jj < nqki; jj++)
                    c[(size_t)jj * (size_t)ldcv + (size_t)l] -=
                        a[(size_t)i * (size_t)ldav + (size_t)jj] * w;
                c[(size_t)nqki * (size_t)ldcv + (size_t)l] -= w;
            }
        }
    }
    (void)work;
}
