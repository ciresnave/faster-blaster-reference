#include "../test_common.h"
#include <blas_reference.h>

static void assert_sgbequ_near(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define GBEQU_FN sgbequ_
#define GBEQU_LABEL "sgbequ_"
#define GBEQU_REAL_TYPE float
#define GBEQU_ASSERT_NEAR(actual, expected, label) assert_sgbequ_near((actual), (expected), (label))

#include "gbequ_real_test_template.h"
