#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cgelss_value(double real_part, double imag_part) {
    float _Complex value = 0.0F;

    __real__ value = (float)real_part;
    __imag__ value = (float)imag_part;
    return value;
}

static float cgelss_query_value(float _Complex value) {
    return __real__ value;
}

static void assert_cgelss_eq(float _Complex actual, float _Complex expected, float tolerance) {
    ASSERT_EQ_FLT(__real__ actual, __real__ expected, tolerance, "cgelss real component mismatch");
    ASSERT_EQ_FLT(__imag__ actual, __imag__ expected, tolerance, "cgelss imaginary component mismatch");
}

#define GELSS_LABEL "cgelss"
#define GELSS_TYPE float _Complex
#define GELSS_REAL_TYPE float
#define GELSS_CALL cgelss_
#define GELSS_VALUE(real_part, imag_part) make_cgelss_value((real_part), (imag_part))
#define GELSS_QUERY_VALUE(buffer) cgelss_query_value((buffer)[0])
#define GELSS_ASSERT_REAL_EQ(actual, expected, tolerance)                                                              \
    ASSERT_EQ_FLT((actual), (expected), (tolerance), GELSS_LABEL " real result mismatch")
#define GELSS_ASSERT_VALUE_EQ(actual, expected, tolerance) assert_cgelss_eq((actual), (expected), (float)(tolerance))

#include "gelss_complex_test_template.h"

int main(void) {
    GELSS_RUN_COMPLEX_TESTS();
    print_test_summary("cgelss");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
