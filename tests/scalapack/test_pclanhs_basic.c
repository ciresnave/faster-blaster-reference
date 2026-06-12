#include "../test_common.h"

extern float clanhs_(char *norm, int *n, float _Complex *a, int *lda, float *work);
extern float pclanhs_(const char *norm, int *n, const float _Complex *a, int *ia, int *ja, int *desca,
                      float *rwork);

static void assert_pclanhs_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-5F, label);
}

#define SCALAPACK_PLANHS_FN pclanhs_
#define SCALAPACK_PLANHS_DIRECT_FN clanhs_
#define SCALAPACK_PLANHS_LABEL "pclanhs"
#define SCALAPACK_PLANHS_MATRIX_TYPE float _Complex
#define SCALAPACK_PLANHS_REAL_TYPE float
#define SCALAPACK_PLANHS_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PLANHS_ASSERT_EQ(actual, expected, label) assert_pclanhs_eq((actual), (expected), (label))

#include "scalapack_planhs_test_template.h"