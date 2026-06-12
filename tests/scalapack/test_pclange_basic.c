#include "../test_common.h"

extern float clange_(char *norm, int *m, int *n, float _Complex *a, int *lda, float *work);
extern float pclange_(const char *norm, int *m, int *n, const float _Complex *a, int *ia, int *ja, int *desca,
                      float *rwork);

static void assert_pclange_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-5F, label);
}

#define SCALAPACK_PLANGE_FN pclange_
#define SCALAPACK_PLANGE_DIRECT_FN clange_
#define SCALAPACK_PLANGE_LABEL "pclange"
#define SCALAPACK_PLANGE_MATRIX_TYPE float _Complex
#define SCALAPACK_PLANGE_REAL_TYPE float
#define SCALAPACK_PLANGE_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PLANGE_ASSERT_EQ(actual, expected, label) assert_pclange_eq((actual), (expected), (label))

#include "scalapack_plange_test_template.h"