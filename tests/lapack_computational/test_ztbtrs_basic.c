#include "../test_common.h"
#include <blas_reference.h>

#define TBTRS_LABEL "ztbtrs"
#define TBTRS_COMPLEX_TYPE double _Complex
#define TBTRS_CALL ztbtrs_
#define TBTRS_COMPLEX_ZERO (0.0 + 0.0 * _Complex_I)
#define TBTRS_COMPLEX_TWO (2.0 + 0.0 * _Complex_I)
#define TBTRS_COMPLEX_FOUR (4.0 + 0.0 * _Complex_I)
#define TBTRS_ASSERT_EQ(actual, expected, label)                                                                       \
    ASSERT_TRUE(ieee_equal_complex_double((actual), (expected), 1.0E-12), (label))

#include "tbtrs_complex_test_template.h"

int main(void) {
    TBTRS_RUN_COMPLEX_TESTS();
    print_test_summary("ztbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
