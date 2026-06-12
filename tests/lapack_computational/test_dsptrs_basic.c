#include "../test_common.h"
#include <blas_reference.h>

#define SPTRS_LABEL "dsptrs"
#define SPTRS_SCALAR_TYPE double
#define SPTRS_CALL dsptrs_
#define SPTRS_ZERO 0.0
#define SPTRS_ONE 1.0
#define SPTRS_TWO 2.0
#define SPTRS_FOUR 4.0
#define SPTRS_SENTINEL 9.0
#define SPTRS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "sptrs_scalar_test_template.h"

int main(void) {
    SPTRS_RUN_TESTS();
    print_test_summary("dsptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
