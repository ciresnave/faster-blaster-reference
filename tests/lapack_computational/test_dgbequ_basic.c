#include "../test_common.h"
#include <blas_reference.h>

static void assert_dgbequ_near(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define GBEQU_FN dgbequ_
#define GBEQU_LABEL "dgbequ_"
#define GBEQU_REAL_TYPE double
#define GBEQU_ASSERT_NEAR(actual, expected, label) assert_dgbequ_near((actual), (expected), (label))

#include "gbequ_real_test_template.h"
