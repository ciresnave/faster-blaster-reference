extern void pdcopy_(int *n, const double *x, int *ix, int *jx, int *descx, int *incx, double *y, int *iy, int *jy,
                    int *descy, int *incy);

#define SCALAPACK_PCOPY_FN pdcopy_
#define SCALAPACK_PVECTOR_LABEL "pdcopy"
#define SCALAPACK_PVECTOR_TYPE double
#define SCALAPACK_PVECTOR_MAKE(real_part, imag_part) ((double)(real_part))
#define SCALAPACK_PVECTOR_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "scalapack_pcopy_test_template.h"
