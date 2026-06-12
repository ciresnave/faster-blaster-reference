#include "../test_common.h"
#include <blas_reference.h>

#define TPTRI_LABEL "stptri"
#define TPTRI_SCALAR_TYPE float
#define TPTRI_CALL stptri_
#define TPTRI_ZERO 0.0F
#define TPTRI_HALF 0.5F
#define TPTRI_TWO 2.0F
#define TPTRI_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-6F, (label))

#include "tptri_real_test_template.h"

int main(void) {
    TPTRI_RUN_REAL_TESTS();
    print_test_summary("stptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
