#include "../test_common.h"

extern float clangb_(char *norm, int *n, int *kl, int *ku, float _Complex *ab, int *ldab, float *rwork);
extern float pclangb_(const char *norm, int *n, int *kl, int *ku, const float _Complex *ab, int *jab,
                      int *descab, float *rwork);

static void assert_pclangb_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-5F, label);
}

#define SCALAPACK_PLANGB_FN pclangb_
#define SCALAPACK_PLANGB_DIRECT_FN clangb_
#define SCALAPACK_PLANGB_LABEL "pclangb"
#define SCALAPACK_PLANGB_MATRIX_TYPE float _Complex
#define SCALAPACK_PLANGB_REAL_TYPE float
#define SCALAPACK_PLANGB_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PLANGB_ASSERT_EQ(actual, expected, label) assert_pclangb_eq((actual), (expected), (label))

#include "scalapack_plangb_test_template.h"