#include "../test_common.h"
#include <blas_reference.h>

static void assert_cgbtrf_matrix_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define GBTRF_FN cgbtrf_
#define GBTRF_LABEL "cgbtrf_"
#define GBTRF_MATRIX_TYPE float _Complex
#define GBTRF_MATRIX_VALUE(real_part, imag_part)                                                                       \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define GBTRF_ASSERT_MATRIX_EQ(actual, expected, label) assert_cgbtrf_matrix_eq((actual), (expected), (label))

#include "gbtrf_test_template.h"
