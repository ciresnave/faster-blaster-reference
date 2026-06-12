#include "../test_common.h"
#include <blas_reference.h>

#define TPTRI_LABEL "ctptri"
#define TPTRI_MATRIX_TYPE float _Complex
#define TPTRI_CALL ctptri_
#define TPTRI_COMPLEX_ZERO (0.0F + (0.0F * _Complex_I))
#define TPTRI_COMPLEX_HALF (0.5F - (0.0F * _Complex_I))
#define TPTRI_COMPLEX_TWO (2.0F + (0.0F * _Complex_I))
#define TPTRI_ASSERT_COMPLEX_EQ(actual, expected, label)                                                               \
    ASSERT_TRUE(ieee_equal_complex_float((actual), (expected), 1.0E-6F), (label))

#include "tptri_complex_test_template.h"

int main(void) {
    TPTRI_RUN_COMPLEX_TESTS();
    print_test_summary("ctptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
