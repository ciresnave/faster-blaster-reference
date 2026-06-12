extern void psasum_(int *n, float *asum, const float *x, int *ix, int *jx, int *descx, int *incx);

#define SCALAPACK_PASUM_FN psasum_
#define SCALAPACK_PASUM_LABEL "psasum"
#define SCALAPACK_PASUM_VALUE_TYPE float
#define SCALAPACK_PASUM_RESULT_TYPE float
#define SCALAPACK_PASUM_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_pasum_real_test_template.h"