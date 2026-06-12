#include "../test_common.h"
#include <blas_reference.h>

#define TRTRS_LABEL "ztrtrs"
#define TRTRS_MATRIX_TYPE double _Complex
#define TRTRS_CALL ztrtrs_
#define TRTRS_COMPLEX_ZERO (0.0 + (0.0 * _Complex_I))
#define TRTRS_COMPLEX_ONE (1.0 + (0.0 * _Complex_I))
#define TRTRS_COMPLEX_ONE_PLUS_I (1.0 + (1.0 * _Complex_I))
#define TRTRS_COMPLEX_ONE_MINUS_I (1.0 - (1.0 * _Complex_I))
#define TRTRS_COMPLEX_TWO (2.0 + (0.0 * _Complex_I))
#define TRTRS_COMPLEX_TWO_PLUS_I (2.0 + (1.0 * _Complex_I))
#define TRTRS_COMPLEX_TWO_MINUS_I (2.0 - (1.0 * _Complex_I))
#define TRTRS_COMPLEX_FOUR (4.0 + (0.0 * _Complex_I))
#define TRTRS_COMPLEX_FIVE (5.0 + (0.0 * _Complex_I))
#define TRTRS_COMPLEX_SIX_PLUS_TWO_I (6.0 + (2.0 * _Complex_I))
#define TRTRS_ASSERT_COMPLEX_EQ(actual, expected, label)                                                               \
    ASSERT_TRUE(ieee_equal_complex_double((actual), (expected), 1.0E-12), (label))

#include "trtrs_complex_test_template.h"

int main(void) {
    TRTRS_RUN_COMPLEX_TESTS();
    print_test_summary("ztrtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
