#include "../test_common.h"
#include <blas_reference.h>

#define TBTRS_LABEL "dtbtrs"
#define TBTRS_SCALAR_TYPE double
#define TBTRS_CALL dtbtrs_
#define TBTRS_ZERO 0.0
#define TBTRS_TWO 2.0
#define TBTRS_FOUR 4.0
#define TBTRS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "tbtrs_real_test_template.h"

int main(void) {
    TBTRS_RUN_REAL_TESTS();
    print_test_summary("dtbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
