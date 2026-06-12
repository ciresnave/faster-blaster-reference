#include "../test_common.h"
#include <blas_reference.h>

#define TREVC_LABEL "strevc"
#define TREVC_SCALAR_TYPE float
#define TREVC_CALL strevc_
#define TREVC_ZERO 0.0F
#define TREVC_ONE 1.0F
#define TREVC_TWO 2.0F
#define TREVC_THREE 3.0F
#define TREVC_NEG_ONE (-1.0F)
#define TREVC_SENTINEL 99.0F
#define TREVC_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-6F, (label))

#include "trevc_real_test_template.h"

int main(void) {
    TREVC_RUN_REAL_TESTS();
    print_test_summary("strevc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
