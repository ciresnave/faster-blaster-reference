#include "../test_common.h"
#include <blas_reference.h>

static void assert_dgbcon_near(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define GBCON_FN dgbcon_
#define GBCON_LABEL "dgbcon_"
#define GBCON_MATRIX_TYPE double
#define GBCON_REAL_TYPE double
#define GBCON_WORK_TYPE double
#define GBCON_A_VALUE(real_part, imag_part) ((double)(real_part))
#define GBCON_ASSERT_NEAR(actual, expected, label) assert_dgbcon_near((actual), (expected), (label))

#include "gbcon_test_template.h"
