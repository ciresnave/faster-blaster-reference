#include "../test_common.h"

extern void pdiamax_(int *n, int *indx, const double *x, int *ix, int *jx, int *descx, int *incx);
extern void pdiamax(int *n, int *indx, const double *x, int *ix, int *jx, int *descx, int *incx);

#define SCALAPACK_PIAMAX_FN pdiamax_
#define SCALAPACK_PIAMAX_ALIAS_FN pdiamax
#define SCALAPACK_PIAMAX_LABEL "pdiamax"
#define SCALAPACK_PIAMAX_VALUE_TYPE double
#define SCALAPACK_PIAMAX_VALUE(real_part, imag_part) ((double)(real_part))

#include "scalapack_piamax_alias_test_template.h"