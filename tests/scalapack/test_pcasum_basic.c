extern void pcasum_(int *n, float *asum, const float _Complex *x, int *ix, int *jx, int *descx, int *incx);

#define SCALAPACK_PASUM_FN pcasum_
#define SCALAPACK_PASUM_LABEL "pcasum"
#define SCALAPACK_PASUM_VALUE_TYPE float _Complex
#define SCALAPACK_PASUM_RESULT_TYPE float
#define SCALAPACK_PASUM_MAKE_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PASUM_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_pasum_complex_test_template.h"