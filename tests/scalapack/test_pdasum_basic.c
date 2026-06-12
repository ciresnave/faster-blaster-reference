extern void pdasum_(int *n, double *asum, const double *x, int *ix, int *jx, int *descx, int *incx);

#define SCALAPACK_PASUM_FN pdasum_
#define SCALAPACK_PASUM_LABEL "pdasum"
#define SCALAPACK_PASUM_VALUE_TYPE double
#define SCALAPACK_PASUM_RESULT_TYPE double
#define SCALAPACK_PASUM_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_pasum_real_test_template.h"