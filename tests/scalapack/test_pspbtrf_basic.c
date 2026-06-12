#include "../test_common.h"

extern void pspbtrf_(const char *uplo, int *n, int *kd, float *ab, int *iab, int *jab, int *descab, int *info);

static void assert_pspbtrf_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PPBTRF_FN pspbtrf_
#define SCALAPACK_PPBTRF_LABEL "pspbtrf"
#define SCALAPACK_PPBTRF_TYPE float
#define SCALAPACK_PPBTRF_VALUE(real_part, imag_part) (real_part)
#define SCALAPACK_PPBTRF_ASSERT_EQ(actual, expected, label) assert_pspbtrf_eq((actual), (expected), (label))

#include "scalapack_ppbtrf_test_template.h"