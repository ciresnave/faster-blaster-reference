#include "../test_common.h"
#include <blas_reference.h>

#define TPTRS_LABEL "ztptrs"
#define TPTRS_MATRIX_TYPE double _Complex
#define TPTRS_CALL ztptrs_
#define TPTRS_COMPLEX_ZERO 0.0
#define TPTRS_COMPLEX_ONE 1.0
#define TPTRS_COMPLEX_TWO 2.0
#define TPTRS_COMPLEX_FOUR 4.0
#define TPTRS_ASSERT_COMPLEX_EQ(actual, expected, label)                                                               \
    ASSERT_TRUE(ieee_equal_complex_double((actual), (expected), 1.0E-12), (label))

#include "tptrs_complex_test_template.h"

int main(void) {
    TPTRS_RUN_COMPLEX_TESTS();
    print_test_summary("ztptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
