
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cgesdd_complex(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static float cgesdd_query_value(float _Complex value) {
    return __real__(value);
}

#define GESDD_LABEL "cgesdd"
#define GESDD_REAL_TYPE float
#define GESDD_COMPLEX_TYPE float _Complex
#define GESDD_CALL cgesdd_
#define GESDD_VALUE(real_part, imag_part) make_cgesdd_complex((float)(real_part), (float)(imag_part))
#define GESDD_QUERY_VALUE(work_array) cgesdd_query_value((work_array)[0])
#define GESDD_ASSERT_REAL_EQ(actual, expected, tol)                                                                    \
    ASSERT_EQ_FLT((actual), (expected), (tol), GESDD_LABEL " value mismatch")

#include "gesdd_complex_test_template.h"

int main(void) {
    GESDD_RUN_COMPLEX_TESTS();
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
