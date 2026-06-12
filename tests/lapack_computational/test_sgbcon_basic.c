#include "../test_common.h"
#include <blas_reference.h>

static void assert_sgbcon_near(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define GBCON_FN sgbcon_
#define GBCON_LABEL "sgbcon_"
#define GBCON_MATRIX_TYPE float
#define GBCON_REAL_TYPE float
#define GBCON_WORK_TYPE float
#define GBCON_A_VALUE(real_part, imag_part) ((float)(real_part))
#define GBCON_ASSERT_NEAR(actual, expected, label) assert_sgbcon_near((actual), (expected), (label))

#include "gbcon_test_template.h"
