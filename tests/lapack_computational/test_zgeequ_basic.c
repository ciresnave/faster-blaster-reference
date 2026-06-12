#include "../test_common.h"
#include <blas_reference.h>

static void assert_zgeequ_near(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define GEEQU_FN zgeequ_
#define GEEQU_LABEL "zgeequ_"
#define GEEQU_MATRIX_TYPE double _Complex
#define GEEQU_REAL_TYPE double
#define GEEQU_VALUE(real_part, imag_part) ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define GEEQU_ASSERT_NEAR(actual, expected, label) assert_zgeequ_near((actual), (expected), (label))

#include "geequ_test_template.h"
