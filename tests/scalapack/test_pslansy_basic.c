#include "../test_common.h"

extern float slansy_(char *norm, char *uplo, int *n, float *a, int *lda, float *work);
extern float pslansy_(const char *norm, const char *uplo, int *n, const float *a, int *ia, int *ja, int *desca,
                      float *work);

static void assert_pslansy_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PLANSY_FN pslansy_
#define SCALAPACK_PLANSY_DIRECT_FN slansy_
#define SCALAPACK_PLANSY_LABEL "pslansy"
#define SCALAPACK_PLANSY_MATRIX_TYPE float
#define SCALAPACK_PLANSY_REAL_TYPE float
#define SCALAPACK_PLANSY_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PLANSY_ASSERT_EQ(actual, expected, label) assert_pslansy_eq((actual), (expected), (label))

#include "scalapack_plansy_test_template.h"