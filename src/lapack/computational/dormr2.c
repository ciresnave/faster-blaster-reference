#include <blas_reference.h>
#include <math.h>

/*
 * DORMR2 - Apply elementary reflectors from an RQ factorization to a
 * matrix C (unblocked algorithm).
 *
 * H(i) = I - tau(i)*v(i)*v(i)^T, v(i) stored in row i of A.
 * RQ: apply reflectors to rows (side='L') or columns (side='R') of C.
 */
LAPACK_KERNEL FBR_EXPORT void dormr2_(char *side, char *trans, int *m, int *n, int *k,
                                       double *a, int *lda, double *tau,
                                       double *c, int *ldc, double *work, int *info) {
    const int mv   = *m;
    const int nv   = *n;
    const int kv   = *k;
    const int ldav = *lda;
    const int ldcv = *ldc;
    *info = 0;

    if (mv == 0 || nv == 0 || kv == 0) return;

    const int left    = (side[0]  == 'L' || side[0]  == 'l');
    const int notrans = (trans[0] == 'N' || trans[0] == 'n');
    const int nq      = left ? mv : nv;  /* order of Q */

    /* Determine direction of applying reflectors */
    int i1, i2, istep;
    if ((left && !notrans) || (!left && notrans)) {
        i1 = 0; i2 = kv - 1; istep = 1;
    } else {
        i1 = kv - 1; i2 = 0; istep = -1;
    }

    /* Apply each reflector H(i). For RQ, the i-th reflector acts on a
     * sub-row of A of length nq-kv+i+1 (0-indexed). The vector ends at
     * column nq-kv+i (0-indexed). */
    for (int i = i1; i != i2 + istep; i += istep) {
        double taui = tau[i];
        if (taui == 0.0) continue;

        int vlen = nq - kv + i + 1;  /* length of reflector vector */

        /* v is stored in row i of A, columns 0..vlen-1 (row-major row storage,
         * column-major means step between elements is ldav). */
        /* In column-major A, row i is a[i + 0*lda], a[i + 1*lda], ..., a[i + (vlen-1)*lda] */
        /* The last element is the implicit 1; save and set */
        double saved = a[(size_t)(vlen - 1) * (size_t)ldav + (size_t)i];
        a[(size_t)(vlen - 1) * (size_t)ldav + (size_t)i] = 1.0;

        if (left) {
            /* Apply H from left to C(nq-vlen:nq-1, 0:nv-1).
             * row offset = nq - vlen */
            int row_off = nq - vlen;
            /* For each column j of C: w[j] = v^T * C(row_off:row_off+vlen-1, j) */
            for (int j = 0; j < nv; j++) {
                double w = 0.0;
                for (int l = 0; l < vlen; l++) {
                    w += a[(size_t)l * (size_t)ldav + (size_t)i] *
                         c[(size_t)j * (size_t)ldcv + (size_t)(row_off + l)];
                }
                w *= taui;
                for (int l = 0; l < vlen; l++) {
                    c[(size_t)j * (size_t)ldcv + (size_t)(row_off + l)] -=
                        a[(size_t)l * (size_t)ldav + (size_t)i] * w;
                }
            }
        } else {
            /* Apply H from right to C(0:mv-1, nq-vlen:nq-1). */
            int col_off = nq - vlen;
            for (int j = 0; j < mv; j++) {
                double w = 0.0;
                for (int l = 0; l < vlen; l++) {
                    w += a[(size_t)l * (size_t)ldav + (size_t)i] *
                         c[(size_t)(col_off + l) * (size_t)ldcv + (size_t)j];
                }
                w *= taui;
                for (int l = 0; l < vlen; l++) {
                    c[(size_t)(col_off + l) * (size_t)ldcv + (size_t)j] -=
                        a[(size_t)l * (size_t)ldav + (size_t)i] * w;
                }
            }
        }

        a[(size_t)(vlen - 1) * (size_t)ldav + (size_t)i] = saved;
    }
    (void)work;
}
