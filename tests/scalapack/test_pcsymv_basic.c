#include "../test_common.h"

extern void pcsymv(const char *uplo, int *n, float _Complex *alpha, const float _Complex *a, int *ia, int *ja,
                   int *desca, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
                   float _Complex *beta, float _Complex *y, int *iy, int *jy, int *descy, int *incy);

static void assert_pcsymv_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PSYMV_FN pcsymv
#define SCALAPACK_PSYMV_LABEL "pcsymv"
#define SCALAPACK_PSYMV_TYPE float _Complex
#define SCALAPACK_PSYMV_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PSYMV_ZERO() csetf(0.0f, 0.0f)
#define SCALAPACK_PSYMV_ASSERT_EQ(actual, expected, label) assert_pcsymv_eq((actual), (expected), (label))

#include "scalapack_psymv_test_template.h"
