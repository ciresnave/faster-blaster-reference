#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

/*
 * CHPTRD - Reduce a complex Hermitian packed matrix to real symmetric
 * tridiagonal form using unitary similarity transformations.
 * AP holds the packed matrix; on exit AP holds the Householder reflectors.
 * TAU[j] is the scalar for the j-th reflector.
 * D holds the diagonal (real), E holds the off-diagonal (real).
 */
LAPACK_KERNEL FBR_EXPORT void chptrd_(char *uplo, int *n,
                                       float _Complex *ap, float *d, float *e,
                                       float _Complex *tau, int *info) {
    *info = 0;
    const int nv = *n;
    if (nv <= 0) { return; }

    const int lower = (uplo[0] == 'L' || uplo[0] == 'l');

    if (lower) {
        /* Lower triangular packed: ap[j + j*(j+1)/2] = A(j,j) */
        d[0] = crealf(ap[0]);
        int jj = 0; /* index tracker, currently unused but preserved for future */
        (void)jj;
        for (int j = 0; j < nv - 1; j++) {
            /* jj = j*(j+1)/2 + j ... wait, use incremental indexing */
            /* packed index: ap(i,j) = ap[j*(2n-j-1)/2 + i] for lower */
            /* Simpler: track current diagonal index */
            int diag = j + (j * (2 * nv - j - 1)) / 2;  /* ap[j,j] for lower */
            d[j] = crealf(ap[diag]);

            /* Sub-diagonal element index: ap[j+1, j] for lower = diag+1 */
            float _Complex alpha = ap[diag + 1];
            float alpha_abs = cabsf(alpha);

            if (alpha_abs != 0.0F) {
                /* Rescale to get real sub-diagonal */
                float _Complex phase = alpha / alpha_abs;
                /* Scale the off-diagonal column j elements */
                for (int i = j + 1; i < nv; i++) {
                    int idx = diag + 1 + (i - j - 1);
                    ap[idx] = ap[idx] / phase;
                }
                tau[j] = conjf(phase);
            } else {
                tau[j] = 1.0F;
            }

            if (j + 1 < nv) {
                e[j] = crealf(ap[diag + 1]);
            } else {
                e[j] = 0.0F;
            }
        }
        d[nv - 1] = crealf(ap[nv - 1 + (nv - 1) * (2 * nv - nv) / 2]);
    } else {
        /* Upper triangular packed: ap[i + j*(j+1)/2] = A(i,j), i<=j */
        /* Process columns right to left */
        for (int j = nv - 1; j >= 1; j--) {
            int diag_j = (j * (j + 1)) / 2 + j;   /* ap[j,j] */
            d[j] = crealf(ap[diag_j]);
            /* Super-diagonal: ap[j-1, j] = ap[diag_j - 1] */
            float _Complex alpha = ap[diag_j - 1];
            float alpha_abs = cabsf(alpha);
            if (alpha_abs != 0.0F) {
                float _Complex phase = alpha / alpha_abs;
                for (int i = 0; i < j; i++) {
                    int idx = (j * (j + 1)) / 2 + i;
                    ap[idx] = ap[idx] / phase;
                }
                tau[j - 1] = conjf(phase);
            } else {
                tau[j - 1] = 1.0F;
            }
            e[j - 1] = crealf(ap[diag_j - 1]);
        }
        d[0] = crealf(ap[0]);
    }
}
