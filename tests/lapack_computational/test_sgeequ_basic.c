#include "../test_common.h"
#include <blas_reference.h>

static void assert_sgeequ_near(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define GEEQU_FN sgeequ_
#define GEEQU_LABEL "sgeequ_"
#define GEEQU_MATRIX_TYPE float
#define GEEQU_REAL_TYPE float
#define GEEQU_VALUE(real_part, imag_part) ((float)(real_part))
#define GEEQU_ASSERT_NEAR(actual, expected, label) assert_sgeequ_near((actual), (expected), (label))

#include "geequ_test_template.h"
