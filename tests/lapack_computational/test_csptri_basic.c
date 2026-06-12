#include "../test_common.h"
#include <blas_reference.h>

#define SPTRI_LABEL "csptri"
#define SPTRI_SCALAR_TYPE float _Complex
#define SPTRI_CALL csptri_
#define SPTRI_ZERO (0.0F + 0.0F * _Complex_I)
#define SPTRI_ONE (1.0F + 0.0F * _Complex_I)
#define SPTRI_TWO (2.0F + 0.0F * _Complex_I)
#define SPTRI_HALF (0.5F + 0.0F * _Complex_I)
#define SPTRI_SENTINEL (9.0F + 0.25F * _Complex_I)
#define SPTRI_ASSERT_EQ(actual, expected, label)                                                                       \
    do {                                                                                                               \
        ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0E-5F, label " real");                                       \
        ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0E-5F, label " imag");                                       \
    } while (0)

#include "sptri_scalar_test_template.h"

int main(void) {
    SPTRI_RUN_TESTS();
    print_test_summary("csptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
