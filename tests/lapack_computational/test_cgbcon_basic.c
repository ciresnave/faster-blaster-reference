#include "../test_common.h"
#include <blas_reference.h>

static void assert_cgbcon_near(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define GBCON_FN cgbcon_
#define GBCON_LABEL "cgbcon_"
#define GBCON_MATRIX_TYPE float _Complex
#define GBCON_REAL_TYPE float
#define GBCON_WORK_TYPE float _Complex
#define GBCON_A_VALUE(real_part, imag_part) ((float _Complex)((float)(real_part) + (float)(imag_part) * _Complex_I))
#define GBCON_ASSERT_NEAR(actual, expected, label) assert_cgbcon_near((actual), (expected), (label))

#include "gbcon_test_template.h"
