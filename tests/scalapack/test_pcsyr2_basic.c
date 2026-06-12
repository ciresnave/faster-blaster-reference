#include "../test_common.h"

extern void pcsyr2(const char *uplo, int *n, float _Complex *alpha, const float _Complex *x, int *ix, int *jx,
                   int *descx, int *incx, const float _Complex *y, int *iy, int *jy, int *descy, int *incy,
                   float _Complex *a, int *ia, int *ja, int *desca);

static void assert_pcsyr2_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PSYR2_FN pcsyr2
#define SCALAPACK_PSYR2_LABEL "pcsyr2"
#define SCALAPACK_PSYR2_TYPE float _Complex
#define SCALAPACK_PSYR2_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PSYR2_ASSERT_EQ(actual, expected, label) assert_pcsyr2_eq((actual), (expected), (label))

#include "scalapack_psyr2_test_template.h"
