#include "../test_common.h"

extern void pslapiv_(int *forwrd, int *m, int *n, float *x, int *ix, int *jx, int *descx, int *ipiv,
                     int *descipiv);

#define SCALAPACK_PLAPIV_FN pslapiv_
#define SCALAPACK_PLAPIV_LABEL "pslapiv"
#define SCALAPACK_PLAPIV_VALUE_TYPE float
#define SCALAPACK_PLAPIV_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PLAPIV_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_plapiv_test_template.h"