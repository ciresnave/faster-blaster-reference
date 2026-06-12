#include "../test_common.h"
#include <blas_reference.h>

static void assert_cgbtrs_scalar_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define GBTRS_FN cgbtrs_
#define GBTRS_LABEL "cgbtrs_"
#define GBTRS_SCALAR_TYPE float _Complex
#define GBTRS_SCALAR_VALUE(real_part, imag_part)                                                                       \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define GBTRS_ASSERT_SCALAR_EQ(actual, expected, label) assert_cgbtrs_scalar_eq((actual), (expected), (label))

#include "gbtrs_test_template.h"
