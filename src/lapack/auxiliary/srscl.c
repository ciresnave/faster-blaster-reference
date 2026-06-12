/**
 * @file srscl.c
 * @brief SRSCL - Rescale vector: x := (1/alpha) * x
 * Multiplies an n-element vector x by the reciprocal of alpha, avoiding
 * overflow
 */

#include <float.h>
#include <stdint.h>

#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void srscl_(int *n, float *alpha, float *x, int *incx) {
    int count = (n != NULL) ? *n : 0;
    int stride = (incx != NULL) ? *incx : 1;
    float cden;
    float cnum = 1.0F;
    float smlnum = FLT_MIN;
    float bignum = 1.0F / smlnum;
    int offset;

    if (count <= 0 || stride == 0 || alpha == NULL || x == NULL) {
        return;
    }

    cden = *alpha;
    offset = (stride > 0) ? 0 : (1 - count) * stride;

    for (;;) {
        float cden1 = cden * smlnum;
        float cnum1 = cnum / bignum;
        float mul;
        int done = 0;
        int index = offset;

        if (fabsf(cden1) > fabsf(cnum) && cnum != 0.0F) {
            mul = smlnum;
            cden = cden1;
        } else if (fabsf(cnum1) > fabsf(cden)) {
            mul = bignum;
            cnum = cnum1;
        } else {
            mul = cnum / cden;
            done = 1;
        }

        for (int i = 0; i < count; ++i) {
            x[index] *= mul;
            index += stride;
        }

        if (done) {
            return;
        }
    }
}
