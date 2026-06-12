extern void pdnrm2_(int *n, double *norm, const double *x, int *ix, int *jx, int *descx, int *incx);

#define SCALAPACK_PNRM2_FN pdnrm2_
#define SCALAPACK_PNRM2_LABEL "pdnrm2"
#define SCALAPACK_PNRM2_VALUE_TYPE double
#define SCALAPACK_PNRM2_RESULT_TYPE double
#define SCALAPACK_PNRM2_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_pnrm2_real_test_template.h"