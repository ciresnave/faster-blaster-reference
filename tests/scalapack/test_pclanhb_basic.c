#include "../test_common.h"

extern float clanhb_(char *norm, char *uplo, int *n, int *k, float _Complex *ab, int *ldab, float *work);
extern float pclanhb_(const char *norm, const char *uplo, int *n, int *k, const float _Complex *ab, int *jab,
                      int *descab, float *rwork);

static void assert_pclanhb_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-5F, label);
}

#define SCALAPACK_PLANHB_FN pclanhb_
#define SCALAPACK_PLANHB_DIRECT_FN clanhb_
#define SCALAPACK_PLANHB_LABEL "pclanhb"
#define SCALAPACK_PLANHB_MATRIX_TYPE float _Complex
#define SCALAPACK_PLANHB_REAL_TYPE float
#define SCALAPACK_PLANHB_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PLANHB_ASSERT_EQ(actual, expected, label) assert_pclanhb_eq((actual), (expected), (label))

#include "scalapack_planhb_test_template.h"
