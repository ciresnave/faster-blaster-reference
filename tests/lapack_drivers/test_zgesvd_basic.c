
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_zgesvd_complex(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static double zgesvd_query_value(double _Complex value) {
    return (double)__real__(value);
}

#define GESVD_LABEL "zgesvd"
#define GESVD_REAL_TYPE double
#define GESVD_COMPLEX_TYPE double _Complex
#define GESVD_CALL zgesvd_
#define GESVD_VALUE(real_part, imag_part) make_zgesvd_complex((double)(real_part), (double)(imag_part))
#define GESVD_QUERY_VALUE(work_array) zgesvd_query_value((work_array)[0])

#include "gesvd_complex_test_template.h"

int main(void) {
    GESVD_RUN_COMPLEX_TESTS();
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
