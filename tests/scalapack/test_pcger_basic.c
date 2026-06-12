#include "../test_common.h"

extern void pcger(int *m, int *n, float _Complex *alpha, const float _Complex *x, int *ix, int *jx, int *descx,
                  int *incx, const float _Complex *y, int *iy, int *jy, int *descy, int *incy, float _Complex *a,
                  int *ia, int *ja, int *desca);

static void assert_pcger_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PGER_FN pcger
#define SCALAPACK_PGER_LABEL "pcger"
#define SCALAPACK_PGER_TYPE float _Complex
#define SCALAPACK_PVALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PGER_ASSERT_EQ(actual, expected, label) assert_pcger_eq((actual), (expected), (label))

#include "scalapack_pger_test_template.h"
