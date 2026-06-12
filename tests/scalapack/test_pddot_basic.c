extern void pddot_(int *n, double *dot, const double *x, int *ix, int *jx, int *descx, int *incx, const double *y,
                   int *iy, int *jy, int *descy, int *incy);

#define SCALAPACK_PDOT_FN pddot_
#define SCALAPACK_PDOT_LABEL "pddot"
#define SCALAPACK_PDOT_TYPE double
#define SCALAPACK_PDOT_VALUE(value) ((double)(value))
#define SCALAPACK_PDOT_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_pdot_real_test_template.h"
