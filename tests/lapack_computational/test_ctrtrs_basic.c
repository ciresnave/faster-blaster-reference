#include "../test_common.h"
#include <blas_reference.h>

#define TRTRS_LABEL "ctrtrs"
#define TRTRS_MATRIX_TYPE float _Complex
#define TRTRS_CALL ctrtrs_
#define TRTRS_COMPLEX_ZERO (0.0F + (0.0F * _Complex_I))
#define TRTRS_COMPLEX_ONE (1.0F + (0.0F * _Complex_I))
#define TRTRS_COMPLEX_ONE_PLUS_I (1.0F + (1.0F * _Complex_I))
#define TRTRS_COMPLEX_ONE_MINUS_I (1.0F - (1.0F * _Complex_I))
#define TRTRS_COMPLEX_TWO (2.0F + (0.0F * _Complex_I))
#define TRTRS_COMPLEX_TWO_PLUS_I (2.0F + (1.0F * _Complex_I))
#define TRTRS_COMPLEX_TWO_MINUS_I (2.0F - (1.0F * _Complex_I))
#define TRTRS_COMPLEX_FOUR (4.0F + (0.0F * _Complex_I))
#define TRTRS_COMPLEX_FIVE (5.0F + (0.0F * _Complex_I))
#define TRTRS_COMPLEX_SIX_PLUS_TWO_I (6.0F + (2.0F * _Complex_I))
#define TRTRS_ASSERT_COMPLEX_EQ(actual, expected, label)                                                               \
    ASSERT_TRUE(ieee_equal_complex_float((actual), (expected), 1.0E-6F), (label))

#include "trtrs_complex_test_template.h"

int main(void) {
    TRTRS_RUN_COMPLEX_TESTS();
    print_test_summary("ctrtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
