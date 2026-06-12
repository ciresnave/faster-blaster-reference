#include "../test_common.h"

extern void pziamax_(int *n, int *indx, const double _Complex *x, int *ix, int *jx, int *descx, int *incx);
extern void pziamax(int *n, int *indx, const double _Complex *x, int *ix, int *jx, int *descx, int *incx);

#define SCALAPACK_PIAMAX_FN pziamax_
#define SCALAPACK_PIAMAX_ALIAS_FN pziamax
#define SCALAPACK_PIAMAX_LABEL "pziamax"
#define SCALAPACK_PIAMAX_VALUE_TYPE double _Complex
#define SCALAPACK_PIAMAX_VALUE(real_part, imag_part) \
    ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))

#include "scalapack_piamax_alias_test_template.h"