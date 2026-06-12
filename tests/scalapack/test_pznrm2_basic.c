extern void pznrm2_(int *n, double *norm, const double _Complex *x, int *ix, int *jx, int *descx, int *incx);

#define SCALAPACK_PNRM2_FN pznrm2_
#define SCALAPACK_PNRM2_LABEL "pznrm2"
#define SCALAPACK_PNRM2_VALUE_TYPE double _Complex
#define SCALAPACK_PNRM2_RESULT_TYPE double
#define SCALAPACK_PNRM2_MAKE_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PNRM2_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_pnrm2_complex_test_template.h"