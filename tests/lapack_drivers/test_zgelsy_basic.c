#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_zgelsy_value(double real_part, double imag_part) {
    double _Complex value = 0.0;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static double zgelsy_query_value(double _Complex value) {
    return __real__ value;
}

static void assert_zgelsy_eq(double _Complex actual, double _Complex expected, double tolerance) {
    ASSERT_EQ_DBL(__real__ actual, __real__ expected, tolerance, "zgelsy real component mismatch");
    ASSERT_EQ_DBL(__imag__ actual, __imag__ expected, tolerance, "zgelsy imaginary component mismatch");
}

#define GELSY_LABEL "zgelsy"
#define GELSY_TYPE double _Complex
#define GELSY_REAL_TYPE double
#define GELSY_CALL zgelsy_
#define GELSY_VALUE(real_part, imag_part) make_zgelsy_value((real_part), (imag_part))
#define GELSY_QUERY_VALUE(buffer) zgelsy_query_value((buffer)[0])
#define GELSY_ASSERT_VALUE_EQ(actual, expected, tolerance) assert_zgelsy_eq((actual), (expected), (double)(tolerance))

#include "gelsy_complex_test_template.h"

int main(void) {
    GELSY_RUN_COMPLEX_TESTS();
    print_test_summary("zgelsy");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
