#include "../test_common.h"
#include <blas_reference.h>

#define TBTRS_LABEL "ctbtrs"
#define TBTRS_COMPLEX_TYPE float _Complex
#define TBTRS_CALL ctbtrs_
#define TBTRS_COMPLEX_ZERO (0.0F + 0.0F * _Complex_I)
#define TBTRS_COMPLEX_TWO (2.0F + 0.0F * _Complex_I)
#define TBTRS_COMPLEX_FOUR (4.0F + 0.0F * _Complex_I)
#define TBTRS_ASSERT_EQ(actual, expected, label)                                                                       \
    ASSERT_TRUE(ieee_equal_complex_float((actual), (expected), 1.0E-5F), (label))

#include "tbtrs_complex_test_template.h"

int main(void) {
    TBTRS_RUN_COMPLEX_TESTS();
    print_test_summary("ctbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
