#include "../test_common.h"
#include <blas_reference.h>

#define ORGQR_LABEL "dorgqr"
#define ORGQR_SCALAR_TYPE double
#define ORGQR_CALL dorgqr_
#define GEQRF_CALL dgeqrf_
#define ORGQR_ZERO 0.0
#define ORGQR_ONE 1.0
#define ORGQR_SENTINEL 7.5
#define ORGQR_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "orgqr_real_test_template.h"

int main(void) {
    ORGQR_RUN_REAL_TESTS();
    print_test_summary("dorgqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
