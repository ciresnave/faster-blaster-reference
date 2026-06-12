extern void pcscal_(int *n, float _Complex *alpha, float _Complex *x, int *ix, int *jx, int *descx, int *incx);

#define SCALAPACK_PSCAL_FN pcscal_
#define SCALAPACK_PVECTOR_LABEL "pcscal"
#define SCALAPACK_PVECTOR_TYPE float _Complex
#define SCALAPACK_PSCALAR_TYPE float _Complex
#define SCALAPACK_PVALUE(real_part, imag_part) csetf((real_part), (imag_part))
#define SCALAPACK_PVECTOR_ASSERT_EQ(actual, expected, label)                                                           \
    do {                                                                                                               \
        float _Complex actual_value__ = (actual);                                                                      \
        float _Complex expected_value__ = (expected);                                                                  \
        ASSERT_EQ_FLT(crealf(actual_value__), crealf(expected_value__), 1.0e-5F, (label));                             \
        ASSERT_EQ_FLT(cimagf(actual_value__), cimagf(expected_value__), 1.0e-5F, (label));                             \
    } while (0)

#include "scalapack_pscal_test_template.h"
