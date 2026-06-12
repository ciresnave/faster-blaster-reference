#include "../test_common.h"
#include <blas_reference.h>

#define TREVC_LABEL "ctrevc"
#define TREVC_MATRIX_TYPE float _Complex
#define TREVC_REAL_TYPE float
#define TREVC_CALL ctrevc_
#define TREVC_ZERO (0.0F + (0.0F * _Complex_I))
#define TREVC_ONE (1.0F + (0.0F * _Complex_I))
#define TREVC_TWO (2.0F + (0.0F * _Complex_I))
#define TREVC_THREE (3.0F + (0.0F * _Complex_I))
#define TREVC_NEG_ONE (-1.0F + (0.0F * _Complex_I))
#define TREVC_SENTINEL (99.0F + (0.0F * _Complex_I))
#define TREVC_ASSERT_EQ(actual, expected, label)                                                                       \
    ASSERT_TRUE(ieee_equal_complex_float((actual), (expected), 1.0E-6F), (label))

#include "trevc_complex_test_template.h"

int main(void) {
    TREVC_RUN_COMPLEX_TESTS();
    print_test_summary("ctrevc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
