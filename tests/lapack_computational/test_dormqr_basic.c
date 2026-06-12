#include "../test_common.h"
#include <blas_reference.h>

#define ORMQR_LABEL "dormqr"
#define ORMQR_SCALAR_TYPE double
#define ORMQR_CALL dormqr_
#define GEQRF_CALL dgeqrf_
#define ORMQR_ZERO 0.0
#define ORMQR_ONE 1.0
#define ORMQR_SENTINEL 6.5
#define ORMQR_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "ormqr_real_test_template.h"

int main(void) {
    ORMQR_RUN_REAL_TESTS();
    print_test_summary("dormqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
