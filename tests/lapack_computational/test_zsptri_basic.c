#include "../test_common.h"
#include <blas_reference.h>

#define SPTRI_LABEL "zsptri"
#define SPTRI_SCALAR_TYPE double _Complex
#define SPTRI_CALL zsptri_
#define SPTRI_ZERO (0.0 + 0.0 * _Complex_I)
#define SPTRI_ONE (1.0 + 0.0 * _Complex_I)
#define SPTRI_TWO (2.0 + 0.0 * _Complex_I)
#define SPTRI_HALF (0.5 + 0.0 * _Complex_I)
#define SPTRI_SENTINEL (9.0 + 0.25 * _Complex_I)
#define SPTRI_ASSERT_EQ(actual, expected, label)                                                                       \
    do {                                                                                                               \
        ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0E-12, label " real");                                         \
        ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0E-12, label " imag");                                         \
    } while (0)

#include "sptri_scalar_test_template.h"

int main(void) {
    SPTRI_RUN_TESTS();
    print_test_summary("zsptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
