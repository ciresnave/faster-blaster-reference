#include "../test_common.h"

extern void pdlapiv_(int *forwrd, int *m, int *n, double *x, int *ix, int *jx, int *descx, int *ipiv,
                     int *descipiv);

#define SCALAPACK_PLAPIV_FN pdlapiv_
#define SCALAPACK_PLAPIV_LABEL "pdlapiv"
#define SCALAPACK_PLAPIV_VALUE_TYPE double
#define SCALAPACK_PLAPIV_VALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PLAPIV_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_plapiv_test_template.h"