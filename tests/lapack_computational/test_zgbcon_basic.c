#include "../test_common.h"
#include <blas_reference.h>

static void assert_zgbcon_near(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define GBCON_FN zgbcon_
#define GBCON_LABEL "zgbcon_"
#define GBCON_MATRIX_TYPE double _Complex
#define GBCON_REAL_TYPE double
#define GBCON_WORK_TYPE double _Complex
#define GBCON_A_VALUE(real_part, imag_part) ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define GBCON_ASSERT_NEAR(actual, expected, label) assert_zgbcon_near((actual), (expected), (label))

#include "gbcon_test_template.h"
