#include "../test_common.h"
#include <blas_reference.h>

#define TPTRS_LABEL "dtptrs"
#define TPTRS_SCALAR_TYPE double
#define TPTRS_CALL dtptrs_
#define TPTRS_ZERO 0.0
#define TPTRS_ONE 1.0
#define TPTRS_TWO 2.0
#define TPTRS_FOUR 4.0
#define TPTRS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "tptrs_real_test_template.h"

int main(void) {
    TPTRS_RUN_REAL_TESTS();
    print_test_summary("dtptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
