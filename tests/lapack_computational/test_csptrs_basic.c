#include "../test_common.h"
#include <blas_reference.h>

#define SPTRS_LABEL "csptrs"
#define SPTRS_SCALAR_TYPE float _Complex
#define SPTRS_CALL csptrs_
#define SPTRS_ZERO (0.0F + 0.0F * _Complex_I)
#define SPTRS_ONE (1.0F + 0.0F * _Complex_I)
#define SPTRS_TWO (2.0F + 0.0F * _Complex_I)
#define SPTRS_FOUR (4.0F + 0.0F * _Complex_I)
#define SPTRS_SENTINEL (9.0F + 0.25F * _Complex_I)
#define SPTRS_ASSERT_EQ(actual, expected, label)                                                                       \
    do {                                                                                                               \
        ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0E-5F, label " real");                                       \
        ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0E-5F, label " imag");                                       \
    } while (0)

#include "sptrs_scalar_test_template.h"

int main(void) {
    SPTRS_RUN_TESTS();
    print_test_summary("csptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
