#include <float.h>
#include <stdint.h>

#include <blas_reference.h>

/* ZDRSCL - Rescale a double complex vector: x := (1/sa) * x. */
LAPACK_AUX FBR_EXPORT void zdrscl_(int *n, double *sa, double _Complex *sx, int *incx) {
    int count = (n != NULL) ? *n : 0;
    int stride = (incx != NULL) ? *incx : 1;
    double cden;
    double cnum = 1.0;
    double smlnum = DBL_MIN;
    double bignum = 1.0 / smlnum;
    int offset;

    if (count <= 0 || stride == 0 || sa == NULL || sx == NULL) {
        return;
    }

    cden = *sa;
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
            sx[index] *= mul;
            index += stride;
        }

        if (done) {
            return;
        }
    }
}
