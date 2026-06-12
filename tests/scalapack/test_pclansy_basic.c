#include "../test_common.h"

extern float clansy_(const char *norm, const char *uplo, const int *n, const float _Complex *a, const int *lda,
                     float *work);
extern float pclansy_(const char *norm, const char *uplo, int *n, const float _Complex *a, int *ia, int *ja,
                      int *desca, float *rwork);

static void assert_pclansy_eq(float actual, float expected, const char *context) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-5f, context);
}

#define SCALAPACK_PLANSY_FN pclansy_
#define SCALAPACK_PLANSY_DIRECT_FN clansy_
#define SCALAPACK_PLANSY_LABEL "pclansy"
#define SCALAPACK_PLANSY_MATRIX_TYPE float _Complex
#define SCALAPACK_PLANSY_REAL_TYPE float
#define SCALAPACK_PLANSY_VALUE(re, im) ((float _Complex)((float)(re) + (float)(im) * _Complex_I))
#define SCALAPACK_PLANSY_ASSERT_EQ(actual, expected, context) assert_pclansy_eq((actual), (expected), (context))

#include "scalapack_plansy_test_template.h"
