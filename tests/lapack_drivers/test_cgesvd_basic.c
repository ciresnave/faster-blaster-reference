
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cgesvd_complex(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static float cgesvd_query_value(float _Complex value) {
    return (float)__real__(value);
}

#define GESVD_LABEL "cgesvd"
#define GESVD_REAL_TYPE float
#define GESVD_COMPLEX_TYPE float _Complex
#define GESVD_CALL cgesvd_
#define GESVD_VALUE(real_part, imag_part) make_cgesvd_complex((float)(real_part), (float)(imag_part))
#define GESVD_QUERY_VALUE(work_array) cgesvd_query_value((work_array)[0])

#include "gesvd_complex_test_template.h"

int main(void) {
    GESVD_RUN_COMPLEX_TESTS();
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
