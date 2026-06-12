extern void pdamax_(int *n, double *amax, int *indx, const double *x, int *ix, int *jx, int *descx, int *incx);

#define SCALAPACK_PAMAX_FN pdamax_
#define SCALAPACK_PAMAX_LABEL "pdamax"
#define SCALAPACK_PAMAX_VALUE_TYPE double
#define SCALAPACK_PAMAX_RESULT_TYPE double
#define SCALAPACK_PAMAX_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_pamax_real_test_template.h"