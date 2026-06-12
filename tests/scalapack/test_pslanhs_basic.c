#include "../test_common.h"

extern float slanhs_(char *norm, int *n, float *a, int *lda, float *work);
extern float pslanhs_(const char *norm, int *n, const float *a, int *ia, int *ja, int *desca, float *work);

static void assert_pslanhs_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PLANHS_FN pslanhs_
#define SCALAPACK_PLANHS_DIRECT_FN slanhs_
#define SCALAPACK_PLANHS_LABEL "pslanhs"
#define SCALAPACK_PLANHS_MATRIX_TYPE float
#define SCALAPACK_PLANHS_REAL_TYPE float
#define SCALAPACK_PLANHS_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PLANHS_ASSERT_EQ(actual, expected, label) assert_pslanhs_eq((actual), (expected), (label))

#include "scalapack_planhs_test_template.h"