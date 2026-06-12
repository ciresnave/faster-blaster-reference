/**
 * @file drscl.c
 * @brief DRSCL - Rescale vector: x := (1/alpha) * x (double)
 */

#include <float.h>
#include <stdint.h>

#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void drscl_(int *n, double *alpha, double *x, int *incx) {
    int count = (n != NULL) ? *n : 0;
    int stride = (incx != NULL) ? *incx : 1;
    double cden;
    double cnum = 1.0;
    double smlnum = DBL_MIN;
    double bignum = 1.0 / smlnum;
    int offset;

    if (count <= 0 || stride == 0 || alpha == NULL || x == NULL) {
        return;
    }

    cden = *alpha;
    offset = (stride > 0) ? 0 : (1 - count) * stride;

    for (;;) {
        double cden1 = cden * smlnum;
        double cnum1 = cnum / bignum;
        double mul;
        int done = 0;
        int index = offset;

        if (fabs(cden1) > fabs(cnum) && cnum != 0.0) {
            mul = smlnum;
            cden = cden1;
        } else if (fabs(cnum1) > fabs(cden)) {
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
