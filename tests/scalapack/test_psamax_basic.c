extern void psamax_(int *n, float *amax, int *indx, const float *x, int *ix, int *jx, int *descx, int *incx);

#define SCALAPACK_PAMAX_FN psamax_
#define SCALAPACK_PAMAX_LABEL "psamax"
#define SCALAPACK_PAMAX_VALUE_TYPE float
#define SCALAPACK_PAMAX_RESULT_TYPE float
#define SCALAPACK_PAMAX_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_pamax_real_test_template.h"