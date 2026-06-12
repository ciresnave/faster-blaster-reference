#include "../test_common.h"

extern float clantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n,
                     const float _Complex *a, const int *lda, float *work);
extern float pclantr_(const char *norm, const char *uplo, const char *diag, int *m, int *n,
                      const float _Complex *a, int *ia, int *ja, int *desca, float *rwork);

static void assert_pclantr_eq(float actual, float expected, const char *context) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-5f, context);
}

#define SCALAPACK_PLANTR_FN pclantr_
#define SCALAPACK_PLANTR_DIRECT_FN clantr_
#define SCALAPACK_PLANTR_LABEL "pclantr"
#define SCALAPACK_PLANTR_MATRIX_TYPE float _Complex
#define SCALAPACK_PLANTR_REAL_TYPE float
#define SCALAPACK_PLANTR_VALUE(re, im) ((float _Complex)((float)(re) + (float)(im) * _Complex_I))
#define SCALAPACK_PLANTR_ASSERT_EQ(actual, expected, context) assert_pclantr_eq((actual), (expected), (context))

#include "scalapack_plantr_test_template.h"
