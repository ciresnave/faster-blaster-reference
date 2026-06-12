#include "../test_common.h"
#include <blas_reference.h>

static void assert_dgeequ_near(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define GEEQU_FN dgeequ_
#define GEEQU_LABEL "dgeequ_"
#define GEEQU_MATRIX_TYPE double
#define GEEQU_REAL_TYPE double
#define GEEQU_VALUE(real_part, imag_part) ((double)(real_part))
#define GEEQU_ASSERT_NEAR(actual, expected, label) assert_dgeequ_near((actual), (expected), (label))

#include "geequ_test_template.h"
