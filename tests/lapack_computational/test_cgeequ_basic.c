#include "../test_common.h"
#include <blas_reference.h>

static void assert_cgeequ_near(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define GEEQU_FN cgeequ_
#define GEEQU_LABEL "cgeequ_"
#define GEEQU_MATRIX_TYPE float _Complex
#define GEEQU_REAL_TYPE float
#define GEEQU_VALUE(real_part, imag_part) ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define GEEQU_ASSERT_NEAR(actual, expected, label) assert_cgeequ_near((actual), (expected), (label))

#include "geequ_test_template.h"
