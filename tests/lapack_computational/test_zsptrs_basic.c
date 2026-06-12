#include "../test_common.h"
#include <blas_reference.h>

#define SPTRS_LABEL "zsptrs"
#define SPTRS_SCALAR_TYPE double _Complex
#define SPTRS_CALL zsptrs_
#define SPTRS_ZERO (0.0 + 0.0 * _Complex_I)
#define SPTRS_ONE (1.0 + 0.0 * _Complex_I)
#define SPTRS_TWO (2.0 + 0.0 * _Complex_I)
#define SPTRS_FOUR (4.0 + 0.0 * _Complex_I)
#define SPTRS_SENTINEL (9.0 + 0.25 * _Complex_I)
#define SPTRS_ASSERT_EQ(actual, expected, label)                                                                       \
    do {                                                                                                               \
        ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0E-12, label " real");                                         \
        ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0E-12, label " imag");                                         \
    } while (0)

#include "sptrs_scalar_test_template.h"

int main(void) {
    SPTRS_RUN_TESTS();
    print_test_summary("zsptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
