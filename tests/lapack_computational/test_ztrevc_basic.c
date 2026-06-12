#include "../test_common.h"
#include <blas_reference.h>

#define TREVC_LABEL "ztrevc"
#define TREVC_MATRIX_TYPE double _Complex
#define TREVC_REAL_TYPE double
#define TREVC_CALL ztrevc_
#define TREVC_ZERO (0.0 + (0.0 * _Complex_I))
#define TREVC_ONE (1.0 + (0.0 * _Complex_I))
#define TREVC_TWO (2.0 + (0.0 * _Complex_I))
#define TREVC_THREE (3.0 + (0.0 * _Complex_I))
#define TREVC_NEG_ONE (-1.0 + (0.0 * _Complex_I))
#define TREVC_SENTINEL (99.0 + (0.0 * _Complex_I))
#define TREVC_ASSERT_EQ(actual, expected, label)                                                                       \
    ASSERT_TRUE(ieee_equal_complex_double((actual), (expected), 1.0E-12), (label))

#include "trevc_complex_test_template.h"

int main(void) {
    TREVC_RUN_COMPLEX_TESTS();
    print_test_summary("ztrevc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
