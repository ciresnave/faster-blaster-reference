#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_zgelss_value(double real_part, double imag_part) {
    double _Complex value = 0.0;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static double zgelss_query_value(double _Complex value) {
    return __real__ value;
}

static void assert_zgelss_eq(double _Complex actual, double _Complex expected, double tolerance) {
    ASSERT_EQ_DBL(__real__ actual, __real__ expected, tolerance, "zgelss real component mismatch");
    ASSERT_EQ_DBL(__imag__ actual, __imag__ expected, tolerance, "zgelss imaginary component mismatch");
}

#define GELSS_LABEL "zgelss"
#define GELSS_TYPE double _Complex
#define GELSS_REAL_TYPE double
#define GELSS_CALL zgelss_
#define GELSS_VALUE(real_part, imag_part) make_zgelss_value((real_part), (imag_part))
#define GELSS_QUERY_VALUE(buffer) zgelss_query_value((buffer)[0])
#define GELSS_ASSERT_REAL_EQ(actual, expected, tolerance)                                                              \
    ASSERT_EQ_DBL((actual), (expected), (tolerance), GELSS_LABEL " real result mismatch")
#define GELSS_ASSERT_VALUE_EQ(actual, expected, tolerance) assert_zgelss_eq((actual), (expected), (double)(tolerance))

#include "gelss_complex_test_template.h"

int main(void) {
    GELSS_RUN_COMPLEX_TESTS();
    print_test_summary("zgelss");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
