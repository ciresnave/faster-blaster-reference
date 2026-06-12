#include "../test_common.h"
#include <blas_reference.h>

#define ORMQR_LABEL "sormqr"
#define ORMQR_SCALAR_TYPE float
#define ORMQR_CALL sormqr_
#define GEQRF_CALL sgeqrf_
#define ORMQR_ZERO 0.0F
#define ORMQR_ONE 1.0F
#define ORMQR_SENTINEL 6.5F
#define ORMQR_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "ormqr_real_test_template.h"

int main(void) {
    ORMQR_RUN_REAL_TESTS();
    print_test_summary("sormqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
