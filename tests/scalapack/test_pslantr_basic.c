#include "../test_common.h"

extern float slantr_(char *norm, char *uplo, char *diag, int *m, int *n, float *a, int *lda, float *work);
extern float pslantr_(const char *norm, const char *uplo, const char *diag, int *m, int *n, const float *a,
                      int *ia, int *ja, int *desca, float *work);

static void assert_pslantr_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PLANTR_FN pslantr_
#define SCALAPACK_PLANTR_DIRECT_FN slantr_
#define SCALAPACK_PLANTR_LABEL "pslantr"
#define SCALAPACK_PLANTR_MATRIX_TYPE float
#define SCALAPACK_PLANTR_REAL_TYPE float
#define SCALAPACK_PLANTR_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PLANTR_ASSERT_EQ(actual, expected, label) assert_pslantr_eq((actual), (expected), (label))

#include "scalapack_plantr_test_template.h"