#include "../test_common.h"
#include <blas_reference.h>

#define TPTRI_LABEL "ztptri"
#define TPTRI_MATRIX_TYPE double _Complex
#define TPTRI_CALL ztptri_
#define TPTRI_COMPLEX_ZERO (0.0 + (0.0 * _Complex_I))
#define TPTRI_COMPLEX_HALF (0.5 - (0.0 * _Complex_I))
#define TPTRI_COMPLEX_TWO (2.0 + (0.0 * _Complex_I))
#define TPTRI_ASSERT_COMPLEX_EQ(actual, expected, label)                                                               \
    ASSERT_TRUE(ieee_equal_complex_double((actual), (expected), 1.0E-12), (label))

#include "tptri_complex_test_template.h"

int main(void) {
    TPTRI_RUN_COMPLEX_TESTS();
    print_test_summary("ztptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
