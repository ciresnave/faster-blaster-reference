#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

/*
 * CLANHT - Compute the value of the one norm, the Frobenius norm, the
 * infinity norm, or the element of the largest absolute value of a complex
 * Hermitian tridiagonal matrix.
 * Returns a float.
 */
LAPACK_KERNEL FBR_EXPORT float clanht_(char *norm, int *n,
                                        float *d, float _Complex *e) {
    const int nv = *n;
    float result = 0.0F;

    if (nv <= 0) { return 0.0F; }

    if (norm[0] == 'M' || norm[0] == 'm') {
        /* Max absolute value */
        for (int i = 0; i < nv; i++) {
            float di = fabsf(d[i]);
            if (di > result) { result = di; }
        }
        for (int i = 0; i < nv - 1; i++) {
            float ei = cabsf(e[i]);
            if (ei > result) { result = ei; }
        }
    } else if (norm[0] == '1' || norm[0] == 'O' || norm[0] == 'o' ||
               norm[0] == 'I' || norm[0] == 'i') {
        /* 1-norm = infinity norm (same for symmetric) = max column sum */
        float *col_sum = (float *)malloc(sizeof(float) * (size_t)nv);
        if (!col_sum) { return 0.0F; }
        for (int i = 0; i < nv; i++) { col_sum[i] = fabsf(d[i]); }
        for (int i = 0; i < nv - 1; i++) {
            float ei = cabsf(e[i]);
            col_sum[i] += ei;
            col_sum[i + 1] += ei;
        }
        for (int i = 0; i < nv; i++) {
            if (col_sum[i] > result) { result = col_sum[i]; }
        }
        free(col_sum);
    } else {
        /* Frobenius norm */
        float sum = 0.0F;
        for (int i = 0; i < nv; i++) {
            sum += d[i] * d[i];
        }
        for (int i = 0; i < nv - 1; i++) {
            float ei = cabsf(e[i]);
            sum += 2.0F * ei * ei;
        }
        result = sqrtf(sum);
    }
    return result;
}
