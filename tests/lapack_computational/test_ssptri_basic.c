#include "../test_common.h"
#include <blas_reference.h>

#define SPTRI_LABEL "ssptri"
#define SPTRI_SCALAR_TYPE float
#define SPTRI_CALL ssptri_
#define SPTRI_ZERO 0.0F
#define SPTRI_ONE 1.0F
#define SPTRI_TWO 2.0F
#define SPTRI_HALF 0.5F
#define SPTRI_SENTINEL 9.0F
#define SPTRI_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-5F, (label))

#include "sptri_scalar_test_template.h"

int main(void) {
    SPTRI_RUN_TESTS();
    print_test_summary("ssptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
