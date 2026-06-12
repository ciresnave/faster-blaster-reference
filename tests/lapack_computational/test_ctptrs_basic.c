#include "../test_common.h"
#include <blas_reference.h>

#define TPTRS_LABEL "ctptrs"
#define TPTRS_MATRIX_TYPE float _Complex
#define TPTRS_CALL ctptrs_
#define TPTRS_COMPLEX_ZERO 0.0F
#define TPTRS_COMPLEX_ONE 1.0F
#define TPTRS_COMPLEX_TWO 2.0F
#define TPTRS_COMPLEX_FOUR 4.0F
#define TPTRS_ASSERT_COMPLEX_EQ(actual, expected, label)                                                               \
    ASSERT_TRUE(ieee_equal_complex_float((actual), (expected), 1.0E-5F), (label))

#include "tptrs_complex_test_template.h"

int main(void) {
    TPTRS_RUN_COMPLEX_TESTS();
    print_test_summary("ctptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
