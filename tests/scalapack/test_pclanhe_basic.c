#include "../test_common.h"

extern float clanhe_(char *norm, char *uplo, int *n, float _Complex *a, int *lda, float *work);
extern float pclanhe_(const char *norm, const char *uplo, int *n, const float _Complex *a, int *ia, int *ja,
                      int *desca, float *rwork);

static void assert_pclanhe_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-5F, label);
}

#define SCALAPACK_PLANHE_FN pclanhe_
#define SCALAPACK_PLANHE_DIRECT_FN clanhe_
#define SCALAPACK_PLANHE_LABEL "pclanhe"
#define SCALAPACK_PLANHE_MATRIX_TYPE float _Complex
#define SCALAPACK_PLANHE_REAL_TYPE float
#define SCALAPACK_PLANHE_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PLANHE_ASSERT_EQ(actual, expected, label) assert_pclanhe_eq((actual), (expected), (label))

#include "scalapack_planhe_test_template.h"