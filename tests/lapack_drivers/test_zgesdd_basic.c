
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_zgesdd_complex(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static double zgesdd_query_value(double _Complex value) {
    return __real__(value);
}

#define GESDD_LABEL "zgesdd"
#define GESDD_REAL_TYPE double
#define GESDD_COMPLEX_TYPE double _Complex
#define GESDD_CALL zgesdd_
#define GESDD_VALUE(real_part, imag_part) make_zgesdd_complex((double)(real_part), (double)(imag_part))
#define GESDD_QUERY_VALUE(work_array) zgesdd_query_value((work_array)[0])
#define GESDD_ASSERT_REAL_EQ(actual, expected, tol)                                                                    \
    ASSERT_EQ_DBL((actual), (expected), (tol), GESDD_LABEL " value mismatch")

#include "gesdd_complex_test_template.h"

int main(void) {
    GESDD_RUN_COMPLEX_TESTS();
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
