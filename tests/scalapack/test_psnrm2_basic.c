extern void psnrm2_(int *n, float *norm, const float *x, int *ix, int *jx, int *descx, int *incx);

#define SCALAPACK_PNRM2_FN psnrm2_
#define SCALAPACK_PNRM2_LABEL "psnrm2"
#define SCALAPACK_PNRM2_VALUE_TYPE float
#define SCALAPACK_PNRM2_RESULT_TYPE float
#define SCALAPACK_PNRM2_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_pnrm2_real_test_template.h"