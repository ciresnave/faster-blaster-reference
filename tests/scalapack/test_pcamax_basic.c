extern void pcamax_(int *n, float *amax, int *indx, const float _Complex *x, int *ix, int *jx, int *descx,
                    int *incx);

#define SCALAPACK_PAMAX_FN pcamax_
#define SCALAPACK_PAMAX_LABEL "pcamax"
#define SCALAPACK_PAMAX_VALUE_TYPE float _Complex
#define SCALAPACK_PAMAX_RESULT_TYPE float
#define SCALAPACK_PAMAX_MAKE_VALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PAMAX_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "scalapack_pamax_complex_test_template.h"