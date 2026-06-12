#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cgelsy_value(double real_part, double imag_part) {
    float _Complex value = 0.0F;

    __real__ value = (float)real_part;
    __imag__ value = (float)imag_part;
    return value;
}

static float cgelsy_query_value(float _Complex value) {
    return __real__ value;
}

static void assert_cgelsy_eq(float _Complex actual, float _Complex expected, float tolerance) {
    ASSERT_EQ_FLT(__real__ actual, __real__ expected, tolerance, "cgelsy real component mismatch");
    ASSERT_EQ_FLT(__imag__ actual, __imag__ expected, tolerance, "cgelsy imaginary component mismatch");
}

#define GELSY_LABEL "cgelsy"
#define GELSY_TYPE float _Complex
#define GELSY_REAL_TYPE float
#define GELSY_CALL cgelsy_
#define GELSY_VALUE(real_part, imag_part) make_cgelsy_value((real_part), (imag_part))
#define GELSY_QUERY_VALUE(buffer) cgelsy_query_value((buffer)[0])
#define GELSY_ASSERT_VALUE_EQ(actual, expected, tolerance) assert_cgelsy_eq((actual), (expected), (float)(tolerance))

#include "gelsy_complex_test_template.h"

int main(void) {
    GELSY_RUN_COMPLEX_TESTS();
    print_test_summary("cgelsy");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
