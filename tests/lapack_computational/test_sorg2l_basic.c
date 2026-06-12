#include "../test_common.h"
#include <blas_reference.h>

#define ORG2L_LABEL "sorg2l"
#define ORG2L_SCALAR_TYPE float
#define ORG2L_CALL sorg2l_
#define GEQL2_CALL sgeql2_
#define ORG2L_ZERO 0.0F
#define ORG2L_ONE 1.0F
#define ORG2L_SENTINEL 7.5F
#define ORG2L_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "org2l_real_test_template.h"

int main(void) {
    ORG2L_RUN_REAL_TESTS();
    print_test_summary("sorg2l_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
