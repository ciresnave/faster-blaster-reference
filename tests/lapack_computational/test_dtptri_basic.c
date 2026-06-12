#include "../test_common.h"
#include <blas_reference.h>

#define TPTRI_LABEL "dtptri"
#define TPTRI_SCALAR_TYPE double
#define TPTRI_CALL dtptri_
#define TPTRI_ZERO 0.0
#define TPTRI_HALF 0.5
#define TPTRI_TWO 2.0
#define TPTRI_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "tptri_real_test_template.h"

int main(void) {
    TPTRI_RUN_REAL_TESTS();
    print_test_summary("dtptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
