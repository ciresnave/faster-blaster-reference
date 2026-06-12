/* slagn2 */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slagn2_(float *a, int *lda, float *b, int *ldb,
                           float *alphar, float *alphai, float *beta, float *q,
                           float *z, int *info) {
    if (!a || !b || !lda || !ldb || !alphar || !alphai || !beta || !info) {
        *info = -1;
        return;
    }

    (void)q;
    (void)z;

    *info = 0;

    const int lda_val = *lda;
    const int ldb_val = *ldb;
    const float a11 = a[0];
    const float a12 = a[lda_val];
    const float a21 = a[1];
    const float a22 = a[1 + lda_val];
    const float b11 = b[0];
    const float b12 = b[ldb_val];
    const float b21 = b[1];
    const float b22 = b[1 + ldb_val];

    const float b_det = (b11 * b22) - (b12 * b21);
    if (fabsf(b_det) < 1.0E-7F) {
        *alphar = a11;
        *alphai = 0.0F;
        *beta = b11;
        if (fabsf(*beta) < 1.0E-7F) {
            *beta = 1.0F;
            *alphar = 0.0F;
        }
        return;
    }

    const float inv_b_det = 1.0F / b_det;
    const float binv_a11 = inv_b_det * ((b22 * a11) - (b12 * a21));
    const float binv_a12 = inv_b_det * ((b22 * a12) - (b12 * a22));
    const float binv_a21 = inv_b_det * ((-b21 * a11) + (b11 * a21));
    const float binv_a22 = inv_b_det * ((-b21 * a12) + (b11 * a22));
    const float trace = binv_a11 + binv_a22;
    const float det = (binv_a11 * binv_a22) - (binv_a12 * binv_a21);
    const float disc = ((trace * trace) / 4.0F) - det;

    if (disc >= 0.0F) {
        const float sqrt_disc = sqrtf(disc);
        *alphar = (trace / 2.0F) + sqrt_disc;
        *alphai = 0.0F;
        *beta = 1.0F;
    } else {
        *alphar = trace / 2.0F;
        *alphai = sqrtf(-disc);
        *beta = 1.0F;
    }
}
