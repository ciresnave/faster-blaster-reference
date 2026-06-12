#include "../test_common.h"
#include <blas_reference.h>

#define TREVC_LABEL "dtrevc"
#define TREVC_SCALAR_TYPE double
#define TREVC_CALL dtrevc_
#define TREVC_ZERO 0.0
#define TREVC_ONE 1.0
#define TREVC_TWO 2.0
#define TREVC_THREE 3.0
#define TREVC_NEG_ONE (-1.0)
#define TREVC_SENTINEL 99.0
#define TREVC_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "trevc_real_test_template.h"

int main(void) {
    TREVC_RUN_REAL_TESTS();
    print_test_summary("dtrevc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
