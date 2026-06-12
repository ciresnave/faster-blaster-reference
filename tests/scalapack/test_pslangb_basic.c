#include "../test_common.h"

extern float slangb_(char *norm, int *n, int *kl, int *ku, float *ab, int *ldab, float *work);
extern float pslangb_(const char *norm, int *n, int *kl, int *ku, const float *ab, int *jab,
                      int *descab, float *work);

static void assert_pslangb_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PLANGB_FN pslangb_
#define SCALAPACK_PLANGB_DIRECT_FN slangb_
#define SCALAPACK_PLANGB_LABEL "pslangb"
#define SCALAPACK_PLANGB_MATRIX_TYPE float
#define SCALAPACK_PLANGB_REAL_TYPE float
#define SCALAPACK_PLANGB_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PLANGB_ASSERT_EQ(actual, expected, label) assert_pslangb_eq((actual), (expected), (label))

#include "scalapack_plangb_test_template.h"