#include "../test_common.h"
#include <blas_reference.h>

#define ORG2L_LABEL "dorg2l"
#define ORG2L_SCALAR_TYPE double
#define ORG2L_CALL dorg2l_
#define GEQL2_CALL dgeql2_
#define ORG2L_ZERO 0.0
#define ORG2L_ONE 1.0
#define ORG2L_SENTINEL 7.5
#define ORG2L_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "org2l_real_test_template.h"

int main(void) {
    ORG2L_RUN_REAL_TESTS();
    print_test_summary("dorg2l_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
