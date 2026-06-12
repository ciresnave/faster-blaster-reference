#include "../test_common.h"

extern void pctrsv_(const char *uplo, const char *trans, const char *diag, int *n, const float _Complex *a,
                    int *ia, int *ja, int *desca, float _Complex *x, int *ix, int *jx, int *descx, int *incx);

static void assert_pctrsv_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PTRSV_FN pctrsv_
#define SCALAPACK_PTRSV_LABEL "pctrsv"
#define SCALAPACK_PTRSV_TYPE float _Complex
#define SCALAPACK_PVALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PTRSV_ASSERT_EQ(actual, expected, label) assert_pctrsv_eq((actual), (expected), (label))

#include "scalapack_ptrsv_test_template.h"
