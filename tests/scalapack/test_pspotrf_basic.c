#include "../test_common.h"

extern void pspotrf_(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *info);

static void assert_pspotrf_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PPOTRF_FN pspotrf_
#define SCALAPACK_PPOTRF_LABEL "pspotrf"
#define SCALAPACK_PPOTRF_TYPE float
#define SCALAPACK_PPOTRF_VALUE(real_part, imag_part) (real_part)
#define SCALAPACK_PPOTRF_ASSERT_EQ(actual, expected, label) assert_pspotrf_eq((actual), (expected), (label))

#include "scalapack_ppotrf_test_template.h"