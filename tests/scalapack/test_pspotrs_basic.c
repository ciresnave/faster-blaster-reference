#include "../test_common.h"

extern void pspotrs_(const char *uplo, int *n, int *nrhs, const float *a, int *ia, int *ja, int *desca,
                     float *b, int *ib, int *jb, int *descb, int *info);

static void assert_pspotrs_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PPOTRS_FN pspotrs_
#define SCALAPACK_PPOTRS_LABEL "pspotrs"
#define SCALAPACK_PPOTRS_TYPE float
#define SCALAPACK_PPOTRS_VALUE(real_part, imag_part) (real_part)
#define SCALAPACK_PPOTRS_ASSERT_EQ(actual, expected, label) assert_pspotrs_eq((actual), (expected), (label))

#include "scalapack_ppotrs_test_template.h"