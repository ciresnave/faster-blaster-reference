#include "../test_common.h"

extern float slantb_(char *norm, char *uplo, char *diag, int *n, int *k, float *ab, int *ldab, float *work);
extern float pslantb_(const char *norm, const char *uplo, const char *diag, int *n, int *k, const float *ab,
                      int *jab, int *descab, float *work);

static void assert_pslantb_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PLANTB_FN pslantb_
#define SCALAPACK_PLANTB_DIRECT_FN slantb_
#define SCALAPACK_PLANTB_LABEL "pslantb"
#define SCALAPACK_PLANTB_MATRIX_TYPE float
#define SCALAPACK_PLANTB_REAL_TYPE float
#define SCALAPACK_PLANTB_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PLANTB_ASSERT_EQ(actual, expected, label) assert_pslantb_eq((actual), (expected), (label))

#include "scalapack_plantb_test_template.h"