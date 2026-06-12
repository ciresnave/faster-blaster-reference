#include "../test_common.h"
#include <blas_reference.h>

#define ORGQR_LABEL "sorgqr"
#define ORGQR_SCALAR_TYPE float
#define ORGQR_CALL sorgqr_
#define GEQRF_CALL sgeqrf_
#define ORGQR_ZERO 0.0F
#define ORGQR_ONE 1.0F
#define ORGQR_SENTINEL 7.5F
#define ORGQR_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "orgqr_real_test_template.h"

int main(void) {
    ORGQR_RUN_REAL_TESTS();
    print_test_summary("sorgqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
