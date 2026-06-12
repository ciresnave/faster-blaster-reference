#include "../test_common.h"

extern double zlangb_(char *norm, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, double *rwork);
extern double pzlangb_(const char *norm, int *n, int *kl, int *ku, const double _Complex *ab, int *jab,
                       int *descab, double *rwork);

static void assert_pzlangb_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PLANGB_FN pzlangb_
#define SCALAPACK_PLANGB_DIRECT_FN zlangb_
#define SCALAPACK_PLANGB_LABEL "pzlangb"
#define SCALAPACK_PLANGB_MATRIX_TYPE double _Complex
#define SCALAPACK_PLANGB_REAL_TYPE double
#define SCALAPACK_PLANGB_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PLANGB_ASSERT_EQ(actual, expected, label) assert_pzlangb_eq((actual), (expected), (label))

#include "scalapack_plangb_test_template.h"