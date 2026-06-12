#include "../test_common.h"
#include <blas_reference.h>

#define TRTRI_LABEL "ctrtri"
#define TRTRI_MATRIX_TYPE float _Complex
#define TRTRI_CALL ctrtri_
#define TRTRI_COMPLEX_ZERO (0.0F + (0.0F * _Complex_I))
#define TRTRI_COMPLEX_ONE (1.0F + (0.0F * _Complex_I))
#define TRTRI_COMPLEX_ONE_PLUS_I (1.0F + (1.0F * _Complex_I))
#define TRTRI_COMPLEX_TWO (2.0F + (0.0F * _Complex_I))
#define TRTRI_COMPLEX_TWO_MINUS_I (2.0F - (1.0F * _Complex_I))
#define TRTRI_COMPLEX_HALF_MINUS_HALF_I (0.5F - (0.5F * _Complex_I))
#define TRTRI_COMPLEX_POINT4_PLUS_POINT2_I (0.4F + (0.2F * _Complex_I))
#define TRTRI_COMPLEX_MINUS_POINT6_PLUS_POINT2_I (-0.6F + (0.2F * _Complex_I))
#define TRTRI_COMPLEX_MINUS_ONE_MINUS_I (-1.0F - (1.0F * _Complex_I))
#define TRTRI_ASSERT_COMPLEX_EQ(actual, expected, label)                                                               \
    ASSERT_TRUE(ieee_equal_complex_float((actual), (expected), 1.0E-6F), (label))

#include "trtri_complex_test_template.h"

int main(void) {
    TRTRI_RUN_COMPLEX_TESTS();
    print_test_summary("ctrtri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
