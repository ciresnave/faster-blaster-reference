#include <float.h>
#include <stdint.h>

#include <blas_reference.h>

/**
 * @brief CSRSCL - Rescale a complex vector: x := (1/sa) * x.
 */
LAPACK_AUX FBR_EXPORT void csrscl_(int *n, float *sa, float _Complex *sx, int *incx) {
    int count = (n != NULL) ? *n : 0;
    int stride = (incx != NULL) ? *incx : 1;
    float cden;
    float cnum = 1.0F;
    float smlnum = FLT_MIN;
    float bignum = 1.0F / smlnum;
    int offset;

    if (count <= 0 || stride == 0 || sa == NULL || sx == NULL) {
        return;
    }

    cden = *sa;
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
            sx[index] *= mul;
            index += stride;
        }

        if (done) {
            return;
        }
    }
}
