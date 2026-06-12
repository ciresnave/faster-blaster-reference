#include "../test_common.h"

extern void pcsyr(const char *uplo, int *n, float _Complex *alpha, const float _Complex *x, int *ix, int *jx,
                  int *descx, int *incx, float _Complex *a, int *ia, int *ja, int *desca);

static void assert_pcsyr_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PSYR_FN pcsyr
#define SCALAPACK_PSYR_LABEL "pcsyr"
#define SCALAPACK_PSYR_TYPE float _Complex
#define SCALAPACK_PSYR_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PSYR_ASSERT_EQ(actual, expected, label) assert_pcsyr_eq((actual), (expected), (label))

#include "scalapack_psyr_test_template.h"
