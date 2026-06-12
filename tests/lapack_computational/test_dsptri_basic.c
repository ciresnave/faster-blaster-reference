#include "../test_common.h"
#include <blas_reference.h>

#define SPTRI_LABEL "dsptri"
#define SPTRI_SCALAR_TYPE double
#define SPTRI_CALL dsptri_
#define SPTRI_ZERO 0.0
#define SPTRI_ONE 1.0
#define SPTRI_TWO 2.0
#define SPTRI_HALF 0.5
#define SPTRI_SENTINEL 9.0
#define SPTRI_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "sptri_scalar_test_template.h"

int main(void) {
    SPTRI_RUN_TESTS();
    print_test_summary("dsptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
