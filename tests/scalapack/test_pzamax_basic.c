extern void pzamax_(int *n, double *amax, int *indx, const double _Complex *x, int *ix, int *jx, int *descx,
                    int *incx);

#define SCALAPACK_PAMAX_FN pzamax_
#define SCALAPACK_PAMAX_LABEL "pzamax"
#define SCALAPACK_PAMAX_VALUE_TYPE double _Complex
#define SCALAPACK_PAMAX_RESULT_TYPE double
#define SCALAPACK_PAMAX_MAKE_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PAMAX_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_pamax_complex_test_template.h"