#include "../test_common.h"
#include <blas_reference.h>

static void assert_zgbequ_near(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define GBEQU_FN zgbequ_
#define GBEQU_LABEL "zgbequ_"
#define GBEQU_MATRIX_TYPE double _Complex
#define GBEQU_REAL_TYPE double
#define GBEQU_MATRIX_VALUE(real_part, imag_part)                                                                       \
    ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define GBEQU_ASSERT_NEAR(actual, expected, label) assert_zgbequ_near((actual), (expected), (label))

#include "gbequ_complex_test_template.h"
