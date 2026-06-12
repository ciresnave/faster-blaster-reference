extern void psscal_(int *n, float *alpha, float *x, int *ix, int *jx, int *descx, int *incx);

#define SCALAPACK_PSCAL_FN psscal_
#define SCALAPACK_PVECTOR_LABEL "psscal"
#define SCALAPACK_PVECTOR_TYPE float
#define SCALAPACK_PSCALAR_TYPE float
#define SCALAPACK_PVALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PVECTOR_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))

#include "scalapack_pscal_test_template.h"
