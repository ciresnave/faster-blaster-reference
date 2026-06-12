#include "../test_common.h"

extern double dlantb_(char *norm, char *uplo, char *diag, int *n, int *k, double *ab, int *ldab, double *work);
extern double pdlantb_(const char *norm, const char *uplo, const char *diag, int *n, int *k, const double *ab,
                       int *jab, int *descab, double *work);

static void assert_pdlantb_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PLANTB_FN pdlantb_
#define SCALAPACK_PLANTB_DIRECT_FN dlantb_
#define SCALAPACK_PLANTB_LABEL "pdlantb"
#define SCALAPACK_PLANTB_MATRIX_TYPE double
#define SCALAPACK_PLANTB_REAL_TYPE double
#define SCALAPACK_PLANTB_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PLANTB_ASSERT_EQ(actual, expected, label) assert_pdlantb_eq((actual), (expected), (label))

#include "scalapack_plantb_test_template.h"