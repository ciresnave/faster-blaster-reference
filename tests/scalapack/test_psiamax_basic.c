#include "../test_common.h"

extern void psiamax_(int *n, int *indx, const float *x, int *ix, int *jx, int *descx, int *incx);
extern void psiamax(int *n, int *indx, const float *x, int *ix, int *jx, int *descx, int *incx);

#define SCALAPACK_PIAMAX_FN psiamax_
#define SCALAPACK_PIAMAX_ALIAS_FN psiamax
#define SCALAPACK_PIAMAX_LABEL "psiamax"
#define SCALAPACK_PIAMAX_VALUE_TYPE float
#define SCALAPACK_PIAMAX_VALUE(real_part, imag_part) ((float)(real_part))

#include "scalapack_piamax_alias_test_template.h"