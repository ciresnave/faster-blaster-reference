#include "../test_common.h"
#include <blas_reference.h>

#define TRTRI_LABEL "dtrtri"
#define TRTRI_SCALAR_TYPE double
#define TRTRI_CALL dtrtri_
#define TRTRI_ZERO 0.0
#define TRTRI_ONE 1.0
#define TRTRI_HALF 0.5
#define TRTRI_TWO 2.0
#define TRTRI_THREE 3.0
#define TRTRI_FOUR 4.0
#define TRTRI_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "trtri_real_test_template.h"

int main(void) {
    TRTRI_RUN_REAL_TESTS();
    print_test_summary("dtrtri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
