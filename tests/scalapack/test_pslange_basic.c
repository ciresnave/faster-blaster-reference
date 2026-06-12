#include "../test_common.h"

extern float slange_(char *norm, int *m, int *n, float *a, int *lda, float *work);
extern float pslange_(const char *norm, int *m, int *n, const float *a, int *ia, int *ja, int *desca,
                      float *work);

static void assert_pslange_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PLANGE_FN pslange_
#define SCALAPACK_PLANGE_DIRECT_FN slange_
#define SCALAPACK_PLANGE_LABEL "pslange"
#define SCALAPACK_PLANGE_MATRIX_TYPE float
#define SCALAPACK_PLANGE_REAL_TYPE float
#define SCALAPACK_PLANGE_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PLANGE_ASSERT_EQ(actual, expected, label) assert_pslange_eq((actual), (expected), (label))

#include "scalapack_plange_test_template.h"