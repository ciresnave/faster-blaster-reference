#include "../test_common.h"
#include <blas_reference.h>

#define UNGQR_LABEL "zungqr"
#define UNGQR_COMPLEX_TYPE double _Complex
#define UNGQR_REAL_TYPE double
#define UNGQR_CALL zungqr_
#define GEQRF_CALL zgeqrf_
#define UNGQR_COMPLEX_ZERO (0.0 + 0.0 * _Complex_I)
#define UNGQR_COMPLEX_ONE (1.0 + 0.0 * _Complex_I)
#define UNGQR_COMPLEX_SENTINEL (7.0 + 0.5 * _Complex_I)
#define UNGQR_ASSERT_COMPLEX_EQ(actual, expected, label)                                                               \
    do {                                                                                                               \
        ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0E-12, label " real");                                         \
        ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0E-12, label " imag");                                         \
    } while (0)
#define UNGQR_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))
#define UNGQR_REAL_FROM_DOUBLE(value) (value)
#define UNGQR_CABS(value) cabs(value)

#include "ungqr_complex_test_template.h"

int main(void) {
    UNGQR_RUN_COMPLEX_TESTS();
    print_test_summary("zungqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
