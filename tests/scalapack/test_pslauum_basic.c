#include "../test_common.h"

extern void slauum_(char *uplo, int *n, float *a, int *lda, int *info);
extern void pslauum_(const char *uplo, int *n, float *a, int *ia, int *ja, int *desca, int *info);

static void assert_pslauum_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PLAUUM_FN pslauum_
#define SCALAPACK_PLAUUM_DIRECT_FN slauum_
#define SCALAPACK_PLAUUM_LABEL "pslauum"
#define SCALAPACK_PLAUUM_VALUE_TYPE float
#define SCALAPACK_PLAUUM_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PLAUUM_ASSERT_EQ(actual, expected, label) assert_pslauum_eq((actual), (expected), (label))

#include "scalapack_plauum_test_template.h"