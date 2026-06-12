#include "../test_common.h"

extern float clantb_(char *norm, char *uplo, char *diag, int *n, int *k, float _Complex *ab, int *ldab,
                     float *rwork);
extern float pclantb_(const char *norm, const char *uplo, const char *diag, int *n, int *k, const float _Complex *ab,
                      int *jab, int *descab, float *rwork);

static void assert_pclantb_eq(float actual, float expected, const char *context) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-5f, context);
}

#define SCALAPACK_PLANTB_FN pclantb_
#define SCALAPACK_PLANTB_DIRECT_FN clantb_
#define SCALAPACK_PLANTB_LABEL "pclantb"
#define SCALAPACK_PLANTB_MATRIX_TYPE float _Complex
#define SCALAPACK_PLANTB_REAL_TYPE float
#define SCALAPACK_PLANTB_VALUE(re, im) ((float _Complex)((float)(re) + (float)(im) * _Complex_I))
#define SCALAPACK_PLANTB_ASSERT_EQ(actual, expected, context) assert_pclantb_eq((actual), (expected), (context))

#include "scalapack_plantb_test_template.h"
