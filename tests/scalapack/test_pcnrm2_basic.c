extern void pcnrm2_(int *n, float *norm, const float _Complex *x, int *ix, int *jx, int *descx, int *incx);

#define SCALAPACK_PNRM2_FN pcnrm2_
#define SCALAPACK_PNRM2_LABEL "pcnrm2"
#define SCALAPACK_PNRM2_VALUE_TYPE float _Complex
#define SCALAPACK_PNRM2_RESULT_TYPE float
#define SCALAPACK_PNRM2_MAKE_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PNRM2_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_pnrm2_complex_test_template.h"