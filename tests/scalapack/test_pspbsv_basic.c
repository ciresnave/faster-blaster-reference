#include "../test_common.h"

extern void pspbsv_(const char *uplo, int *n, int *kd, int *nrhs, float *ab, int *iab, int *jab, int *descab,
                    float *b, int *ib, int *jb, int *descb, int *info);

static void assert_pspbsv_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PPBSV_FN pspbsv_
#define SCALAPACK_PPBSV_LABEL "pspbsv"
#define SCALAPACK_PPBSV_TYPE float
#define SCALAPACK_PPBSV_VALUE(real_part, imag_part) (real_part)
#define SCALAPACK_PPBSV_ASSERT_EQ(actual, expected, label) assert_pspbsv_eq((actual), (expected), (label))

#include "scalapack_ppbsv_test_template.h"