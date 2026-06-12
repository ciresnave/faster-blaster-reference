#include "../test_common.h"
#include <blas_reference.h>

static void assert_dgbtrf_matrix_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define GBTRF_FN dgbtrf_
#define GBTRF_LABEL "dgbtrf_"
#define GBTRF_MATRIX_TYPE double
#define GBTRF_MATRIX_VALUE(real_part, imag_part) ((double)(real_part))
#define GBTRF_ASSERT_MATRIX_EQ(actual, expected, label) assert_dgbtrf_matrix_eq((actual), (expected), (label))

#include "gbtrf_test_template.h"
