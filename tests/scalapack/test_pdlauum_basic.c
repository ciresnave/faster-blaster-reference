#include "../test_common.h"

extern void dlauum_(char *uplo, int *n, double *a, int *lda, int *info);
extern void pdlauum_(const char *uplo, int *n, double *a, int *ia, int *ja, int *desca, int *info);

static void assert_pdlauum_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PLAUUM_FN pdlauum_
#define SCALAPACK_PLAUUM_DIRECT_FN dlauum_
#define SCALAPACK_PLAUUM_LABEL "pdlauum"
#define SCALAPACK_PLAUUM_VALUE_TYPE double
#define SCALAPACK_PLAUUM_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PLAUUM_ASSERT_EQ(actual, expected, label) assert_pdlauum_eq((actual), (expected), (label))

#include "scalapack_plauum_test_template.h"