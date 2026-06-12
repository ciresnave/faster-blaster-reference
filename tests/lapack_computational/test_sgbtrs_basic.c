#include "../test_common.h"
#include <blas_reference.h>

static void assert_sgbtrs_scalar_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define GBTRS_FN sgbtrs_
#define GBTRS_LABEL "sgbtrs_"
#define GBTRS_SCALAR_TYPE float
#define GBTRS_SCALAR_VALUE(real_part, imag_part) ((float)(real_part))
#define GBTRS_ASSERT_SCALAR_EQ(actual, expected, label) assert_sgbtrs_scalar_eq((actual), (expected), (label))

#include "gbtrs_test_template.h"
