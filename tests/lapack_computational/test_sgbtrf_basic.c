#include "../test_common.h"
#include <blas_reference.h>

static void assert_sgbtrf_matrix_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define GBTRF_FN sgbtrf_
#define GBTRF_LABEL "sgbtrf_"
#define GBTRF_MATRIX_TYPE float
#define GBTRF_MATRIX_VALUE(real_part, imag_part) ((float)(real_part))
#define GBTRF_ASSERT_MATRIX_EQ(actual, expected, label) assert_sgbtrf_matrix_eq((actual), (expected), (label))

#include "gbtrf_test_template.h"
