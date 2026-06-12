#include "../test_common.h"

extern void clauum_(char *uplo, int *n, float _Complex *a, int *lda, int *info);
extern void pclauum_(const char *uplo, int *n, float _Complex *a, int *ia, int *ja, int *desca, int *info);

static void assert_pclauum_eq(float _Complex actual,
                              float _Complex expected,
                              const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PLAUUM_FN pclauum_
#define SCALAPACK_PLAUUM_DIRECT_FN clauum_
#define SCALAPACK_PLAUUM_LABEL "pclauum"
#define SCALAPACK_PLAUUM_VALUE_TYPE float _Complex
#define SCALAPACK_PLAUUM_VALUE(real_part, imag_part) \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define SCALAPACK_PLAUUM_ASSERT_EQ(actual, expected, label) \
    assert_pclauum_eq((actual), (expected), (label))

#include "scalapack_plauum_test_template.h"
