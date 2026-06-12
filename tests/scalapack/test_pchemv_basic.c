#include "../test_common.h"

extern void pchemv_(const char *uplo, int *n, float _Complex *alpha, const float _Complex *a, int *ia, int *ja,
                    int *desca, const float _Complex *x, int *ix, int *jx, int *descx, int *incx,
                    float _Complex *beta, float _Complex *y, int *iy, int *jy, int *descy, int *incy);

static void assert_pchemv_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PHEMV_FN pchemv_
#define SCALAPACK_PHEMV_LABEL "pchemv"
#define SCALAPACK_PHEMV_TYPE float _Complex
#define SCALAPACK_PHEMV_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PHEMV_REAL(value) crealf(value)
#define SCALAPACK_PHEMV_CONJ(value) conjf(value)
#define SCALAPACK_PHEMV_ASSERT_EQ(actual, expected, label) assert_pchemv_eq((actual), (expected), (label))

#include "scalapack_phemv_test_template.h"
