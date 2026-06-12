#include "../test_common.h"

extern void zlauum_(char *uplo, int *n, double _Complex *a, int *lda, int *info);
extern void pzlauum_(const char *uplo, int *n, double _Complex *a, int *ia, int *ja, int *desca, int *info);

static void assert_pzlauum_eq(double _Complex actual,
                              double _Complex expected,
                              const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PLAUUM_FN pzlauum_
#define SCALAPACK_PLAUUM_DIRECT_FN zlauum_
#define SCALAPACK_PLAUUM_LABEL "pzlauum"
#define SCALAPACK_PLAUUM_VALUE_TYPE double _Complex
#define SCALAPACK_PLAUUM_VALUE(real_part, imag_part) \
    ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define SCALAPACK_PLAUUM_ASSERT_EQ(actual, expected, label) \
    assert_pzlauum_eq((actual), (expected), (label))

#include "scalapack_plauum_test_template.h"
