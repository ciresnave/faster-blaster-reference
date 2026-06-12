#include "../test_common.h"

extern void pciamax_(int *n, int *indx, const float _Complex *x, int *ix, int *jx, int *descx, int *incx);
extern void pciamax(int *n, int *indx, const float _Complex *x, int *ix, int *jx, int *descx, int *incx);

#define SCALAPACK_PIAMAX_FN pciamax_
#define SCALAPACK_PIAMAX_ALIAS_FN pciamax
#define SCALAPACK_PIAMAX_LABEL "pciamax"
#define SCALAPACK_PIAMAX_VALUE_TYPE float _Complex
#define SCALAPACK_PIAMAX_VALUE(real_part, imag_part) \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))

#include "scalapack_piamax_alias_test_template.h"