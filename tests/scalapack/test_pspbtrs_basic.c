#include "../test_common.h"

extern void pspbtrs_(const char *uplo, int *n, int *kd, int *nrhs, float *ab, int *iab, int *jab, int *descab,
                     float *b, int *ib, int *jb, int *descb, int *info);

static void assert_pspbtrs_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PPBTRS_FN pspbtrs_
#define SCALAPACK_PPBTRS_LABEL "pspbtrs"
#define SCALAPACK_PPBTRS_TYPE float
#define SCALAPACK_PPBTRS_VALUE(real_part, imag_part) (real_part)
#define SCALAPACK_PPBTRS_ASSERT_EQ(actual, expected, label) assert_pspbtrs_eq((actual), (expected), (label))

#include "scalapack_ppbtrs_test_template.h"