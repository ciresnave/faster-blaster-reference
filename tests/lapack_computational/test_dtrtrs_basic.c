#include "../test_common.h"
#include <blas_reference.h>

#define TRTRS_LABEL "dtrtrs"
#define TRTRS_SCALAR_TYPE double
#define TRTRS_CALL dtrtrs_
#define TRTRS_ZERO 0.0
#define TRTRS_ONE 1.0
#define TRTRS_TWO 2.0
#define TRTRS_THREE 3.0
#define TRTRS_FOUR 4.0
#define TRTRS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "trtrs_real_test_template.h"

int main(void) {
    TRTRS_RUN_REAL_TESTS();
    print_test_summary("dtrtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
