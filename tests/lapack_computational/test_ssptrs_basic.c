#include "../test_common.h"
#include <blas_reference.h>

#define SPTRS_LABEL "ssptrs"
#define SPTRS_SCALAR_TYPE float
#define SPTRS_CALL ssptrs_
#define SPTRS_ZERO 0.0F
#define SPTRS_ONE 1.0F
#define SPTRS_TWO 2.0F
#define SPTRS_FOUR 4.0F
#define SPTRS_SENTINEL 9.0F
#define SPTRS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-5F, (label))

#include "sptrs_scalar_test_template.h"

int main(void) {
    SPTRS_RUN_TESTS();
    print_test_summary("ssptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
