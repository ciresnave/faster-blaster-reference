#include "../test_common.h"
#include <blas_reference.h>

static void assert_dgbtrs_scalar_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define GBTRS_FN dgbtrs_
#define GBTRS_LABEL "dgbtrs_"
#define GBTRS_SCALAR_TYPE double
#define GBTRS_SCALAR_VALUE(real_part, imag_part) ((double)(real_part))
#define GBTRS_ASSERT_SCALAR_EQ(actual, expected, label) assert_dgbtrs_scalar_eq((actual), (expected), (label))

#include "gbtrs_test_template.h"
