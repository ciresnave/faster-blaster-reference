extern void pdscal_(int *n, double *alpha, double *x, int *ix, int *jx, int *descx, int *incx);

#define SCALAPACK_PSCAL_FN pdscal_
#define SCALAPACK_PVECTOR_LABEL "pdscal"
#define SCALAPACK_PVECTOR_TYPE double
#define SCALAPACK_PSCALAR_TYPE double
#define SCALAPACK_PVALUE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PVECTOR_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_pscal_test_template.h"
