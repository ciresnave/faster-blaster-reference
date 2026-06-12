#include "../test_common.h"

extern void pctrmv_(const char *uplo, const char *trans, const char *diag, int *n, const float _Complex *a,
                    int *ia, int *ja, int *desca, float _Complex *x, int *ix, int *jx, int *descx, int *incx);

static void assert_pctrmv_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PTRMV_FN pctrmv_
#define SCALAPACK_PTRMV_LABEL "pctrmv"
#define SCALAPACK_PTRMV_TYPE float _Complex
#define SCALAPACK_PVALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PTRMV_ASSERT_EQ(actual, expected, label) assert_pctrmv_eq((actual), (expected), (label))

#include "scalapack_ptrmv_test_template.h"
