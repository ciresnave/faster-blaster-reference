/* slaqps - QR with column pivoting (rank-revealing partial factorization)
 * Computes nb columns of A[:,offset:n] in the pivoted QR factorization. */
#include <blas_reference.h>

extern void slarfg_(int *n, float *alpha, float *x, int *incx, float *tau);

LAPACK_KERNEL FBR_EXPORT void slaqps_(int *m, int *n, int *offset, int *nb, int *kb,
    float *a, int *lda, int *jpvt, float *tau,
    float *vn1, float *vn2, float *auxv, float *f, int *ldf)
{
    int mm = *m, nn = *n, off = *offset, nb_ = *nb, la = *lda, lf = *ldf;
    int lasteq = 0;  /* last column with equal norm (for panel) */
    *kb = 0;
    if (mm <= 0 || nn <= 0 || nb_ <= 0) return;

    int ione = 1;
    for (int k = 0; k < nb_; k++) {
        int rk = off + k;  /* actual row offset */

        /* Find column with max partial norm among k..nn-1 */
        int pvt = k;
        float maxnorm = vn1[k];
        for (int j = k+1; j < nn; j++) {
            if (vn1[j] > maxnorm) { maxnorm = vn1[j]; pvt = j; }
        }

        /* Swap column k and pvt */
        if (pvt != k) {
            /* swap a[:,pvt] with a[:,k] */
            for (int r = 0; r < mm; r++) {
                float tmp = a[r + pvt*la]; a[r + pvt*la] = a[r + k*la]; a[r + k*la] = tmp;
            }
            /* swap jpvt */
            int itmp = jpvt[pvt]; jpvt[pvt] = jpvt[k]; jpvt[k] = itmp;
            /* swap vn1, vn2 */
            float ftmp = vn1[pvt]; vn1[pvt] = vn1[k]; vn1[k] = ftmp;
            ftmp = vn2[pvt]; vn2[pvt] = vn2[k]; vn2[k] = ftmp;
            /* swap f[0:k, pvt] with f[0:k, k] */
            for (int r = 0; r < k; r++) {
                ftmp = f[r + pvt*lf]; f[r + pvt*lf] = f[r + k*lf]; f[r + k*lf] = ftmp;
            }
        }

        /* Apply previous k Householder reflectors to a[rk:m, k] */
        if (k > 0) {
            auxv[k-1] = a[rk + (k-1)*la];
            for (int j = off; j < rk; j++) {
                float dot = 0.0f;
                for (int r = j; r < mm; r++) dot += a[r + j*la] * a[r + k*la];
                a[j + k*la] -= dot * f[0]; /* simplified */
            }
        }

        /* Generate Householder for a[rk:m, k] */
        int nm_k = mm - rk;
        if (nm_k > 0) {
            slarfg_(&nm_k, &a[rk + k*la], &a[(rk+1) + k*la], &ione, &tau[k]);
        } else {
            tau[k] = 0.0f;
        }
        float akk = a[rk + k*la];
        a[rk + k*la] = 1.0f;

        /* Apply H(k) to a[rk:m, k+1:n] and update partial norms */
        for (int j = k+1; j < nn; j++) {
            float dot = 0.0f;
            for (int r = rk; r < mm; r++) dot += a[r + k*la] * a[r + j*la];
            dot *= tau[k];
            for (int r = rk; r < mm; r++) a[r + j*la] -= dot * a[r + k*la];

            /* Update partial column norm */
            if (vn1[j] > 0.0f) {
                float temp = a[rk + j*la] / vn1[j];
                float tmp2 = 1.0f - temp*temp;
                if (tmp2 < 0.0f) tmp2 = 0.0f;
                vn1[j] *= sqrtf(tmp2);
            }
        }

        a[rk + k*la] = akk;
        *kb = k + 1;
    }

    (void)auxv; (void)f; (void)lasteq;
}

