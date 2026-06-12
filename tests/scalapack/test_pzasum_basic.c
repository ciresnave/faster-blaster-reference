extern void pzasum_(int *n, double *asum, const double _Complex *x, int *ix, int *jx, int *descx, int *incx);

#define SCALAPACK_PASUM_FN pzasum_
#define SCALAPACK_PASUM_LABEL "pzasum"
#define SCALAPACK_PASUM_VALUE_TYPE double _Complex
#define SCALAPACK_PASUM_RESULT_TYPE double
#define SCALAPACK_PASUM_MAKE_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PASUM_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_pasum_complex_test_template.h"