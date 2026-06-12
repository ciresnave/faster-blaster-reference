#include "../test_common.h"

extern void pcgemv_(const char *trans, int *m, int *n, float _Complex *alpha, const float _Complex *a, int *ia,
                    int *ja, int *desca, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
                    float _Complex *beta, float _Complex *y, int *iy, int *jy, int *descy, int *incy);

static void assert_pcgemv_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PGEMV_FN pcgemv_
#define SCALAPACK_PGEMV_LABEL "pcgemv"
#define SCALAPACK_PGEMV_TYPE float _Complex
#define SCALAPACK_PVALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PGEMV_ASSERT_EQ(actual, expected, label) assert_pcgemv_eq((actual), (expected), (label))

#include "scalapack_pgemv_test_template.h"
