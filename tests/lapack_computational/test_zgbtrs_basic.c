#include "../test_common.h"
#include <blas_reference.h>

static void assert_zgbtrs_scalar_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define GBTRS_FN zgbtrs_
#define GBTRS_LABEL "zgbtrs_"
#define GBTRS_SCALAR_TYPE double _Complex
#define GBTRS_SCALAR_VALUE(real_part, imag_part)                                                                       \
    ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define GBTRS_ASSERT_SCALAR_EQ(actual, expected, label) assert_zgbtrs_scalar_eq((actual), (expected), (label))

#include "gbtrs_test_template.h"
