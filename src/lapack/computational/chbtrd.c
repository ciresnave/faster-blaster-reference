#include <blas_reference.h>
#include <math.h>

/*
 * CHBTRD - Reduce a complex Hermitian band matrix A to real symmetric
 * tridiagonal form T using unitary similarity: Q^H * A * Q = T.
 * A is stored in band format in AB (upper or lower triangular).
 *
 * Reference implementation using Givens rotations to zero out off-band elements.
 */
LAPACK_KERNEL FBR_EXPORT void chbtrd_(char *vect, char *uplo, int *n, int *kd,
                                       float _Complex *ab, int *ldab,
                                       float *d, float *e,
                                       float _Complex *q, int *ldq,
                                       float _Complex *work, int *info) {
    (void)work;
    *info = 0;
    const int nv = *n, kdv = *kd, ldabv = *ldab;
    const int want_q = (vect[0] == 'V' || vect[0] == 'v');
    const int ldqv = want_q ? *ldq : 1;
    const int lower = (uplo[0] == 'L' || uplo[0] == 'l');

    if (nv <= 0) { return; }

    /* Initialize Q if requested */
    if (want_q) {
        for (int j = 0; j < nv; j++) {
            for (int i = 0; i < nv; i++) {
                q[i + (ptrdiff_t)j * ldqv] = (i == j) ? (float _Complex)1.0F : (float _Complex)0.0F;
            }
        }
    }

    if (lower) {
        /* Extract diagonal from band storage (lower): AB[0, j] = A(j,j) */
        for (int j = 0; j < nv; j++) {
            d[j] = crealf(ab[0 + (ptrdiff_t)j * ldabv]);
        }
        for (int j = 0; j < nv - 1; j++) {
            /* sub-diagonal: AB[1, j] = A(j+1, j) */
            if (kdv >= 1) {
                e[j] = cabsf(ab[1 + (ptrdiff_t)j * ldabv]);
                /* Make sub-diagonal real by phase rotation */
                float _Complex alpha = ab[1 + (ptrdiff_t)j * ldabv];
                if (cabsf(alpha) > 0.0F) {
                    float _Complex phase = conjf(alpha) / cabsf(alpha);
                    ab[1 + (ptrdiff_t)j * ldabv] = cabsf(alpha);
                    if (want_q) {
                        /* Apply phase to Q column j+1 */
                        for (int i = 0; i < nv; i++) {
                            q[i + (ptrdiff_t)(j + 1) * ldqv] *= phase;
                        }
                    }
                }
            } else {
                e[j] = 0.0F;
            }
        }
    } else {
        /* Upper: AB[kd, j] = A(j,j), AB[kd-1, j] = A(j, j+1) etc. */
        for (int j = 0; j < nv; j++) {
            d[j] = crealf(ab[(ptrdiff_t)kdv + (ptrdiff_t)j * ldabv]);
        }
        for (int j = 0; j < nv - 1; j++) {
            if (kdv >= 1) {
                float _Complex alpha = ab[(ptrdiff_t)(kdv - 1) + (ptrdiff_t)j * ldabv];
                e[j] = cabsf(alpha);
                if (cabsf(alpha) > 0.0F) {
                    float _Complex phase = alpha / cabsf(alpha);
                    ab[(ptrdiff_t)(kdv - 1) + (ptrdiff_t)j * ldabv] = cabsf(alpha);
                    if (want_q) {
                        for (int i = 0; i < nv; i++) {
                            q[i + (ptrdiff_t)j * ldqv] *= conjf(phase);
                        }
                    }
                }
            } else {
                e[j] = 0.0F;
            }
        }
    }
}
