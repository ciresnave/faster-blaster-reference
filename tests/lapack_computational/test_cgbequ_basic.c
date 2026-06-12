#include "../test_common.h"
#include <blas_reference.h>

static void assert_cgbequ_near(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define GBEQU_FN cgbequ_
#define GBEQU_LABEL "cgbequ_"
#define GBEQU_MATRIX_TYPE float _Complex
#define GBEQU_REAL_TYPE float
#define GBEQU_MATRIX_VALUE(real_part, imag_part)                                                                       \
    ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define GBEQU_ASSERT_NEAR(actual, expected, label) assert_cgbequ_near((actual), (expected), (label))

#include "gbequ_complex_test_template.h"
