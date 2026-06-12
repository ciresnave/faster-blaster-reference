#include "../test_common.h"

extern double dlangb_(char *norm, int *n, int *kl, int *ku, double *ab, int *ldab, double *work);
extern double pdlangb_(const char *norm, int *n, int *kl, int *ku, const double *ab, int *jab,
                       int *descab, double *work);

static void assert_pdlangb_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PLANGB_FN pdlangb_
#define SCALAPACK_PLANGB_DIRECT_FN dlangb_
#define SCALAPACK_PLANGB_LABEL "pdlangb"
#define SCALAPACK_PLANGB_MATRIX_TYPE double
#define SCALAPACK_PLANGB_REAL_TYPE double
#define SCALAPACK_PLANGB_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PLANGB_ASSERT_EQ(actual, expected, label) assert_pdlangb_eq((actual), (expected), (label))

#include "scalapack_plangb_test_template.h"