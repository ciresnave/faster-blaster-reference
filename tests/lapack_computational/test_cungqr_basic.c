#include "../test_common.h"
#include <blas_reference.h>

#define UNGQR_LABEL "cungqr"
#define UNGQR_COMPLEX_TYPE float _Complex
#define UNGQR_REAL_TYPE float
#define UNGQR_CALL cungqr_
#define GEQRF_CALL cgeqrf_
#define UNGQR_COMPLEX_ZERO (0.0F + 0.0F * _Complex_I)
#define UNGQR_COMPLEX_ONE (1.0F + 0.0F * _Complex_I)
#define UNGQR_COMPLEX_SENTINEL (7.0F + 0.5F * _Complex_I)
#define UNGQR_ASSERT_COMPLEX_EQ(actual, expected, label)                                                               \
    do {                                                                                                               \
        ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0E-5F, label " real");                                       \
        ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0E-5F, label " imag");                                       \
    } while (0)
#define UNGQR_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-5F, (label))
#define UNGQR_REAL_FROM_DOUBLE(value) ((float)(value))
#define UNGQR_CABS(value) cabsf(value)

#include "ungqr_complex_test_template.h"

int main(void) {
    UNGQR_RUN_COMPLEX_TESTS();
    print_test_summary("cungqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
