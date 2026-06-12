#include "../test_common.h"
#include <blas_reference.h>

#define TRTRI_LABEL "strtri"
#define TRTRI_SCALAR_TYPE float
#define TRTRI_CALL strtri_
#define TRTRI_ZERO 0.0F
#define TRTRI_ONE 1.0F
#define TRTRI_HALF 0.5F
#define TRTRI_TWO 2.0F
#define TRTRI_THREE 3.0F
#define TRTRI_FOUR 4.0F
#define TRTRI_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-6F, (label))

#include "trtri_real_test_template.h"

int main(void) {
    TRTRI_RUN_REAL_TESTS();
    print_test_summary("strtri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
