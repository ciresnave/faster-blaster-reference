extern void pzscal_(int *n, double _Complex *alpha, double _Complex *x, int *ix, int *jx, int *descx, int *incx);

#define SCALAPACK_PSCAL_FN pzscal_
#define SCALAPACK_PVECTOR_LABEL "pzscal"
#define SCALAPACK_PVECTOR_TYPE double _Complex
#define SCALAPACK_PSCALAR_TYPE double _Complex
#define SCALAPACK_PVALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PVECTOR_ASSERT_EQ(actual, expected, label)                                                           \
    do {                                                                                                               \
        double _Complex actual_value__ = (actual);                                                                     \
        double _Complex expected_value__ = (expected);                                                                 \
        ASSERT_EQ_DBL(creal(actual_value__), creal(expected_value__), 1.0e-12, (label));                               \
        ASSERT_EQ_DBL(cimag(actual_value__), cimag(expected_value__), 1.0e-12, (label));                               \
    } while (0)

#include "scalapack_pscal_test_template.h"
