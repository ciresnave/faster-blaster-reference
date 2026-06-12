#include "../test_common.h"
#include <blas_reference.h>

#define ORGHR_LABEL "dorghr"
#define ORGHR_SCALAR_TYPE double
#define ORGHR_CALL dorghr_
#define ORGHR_ZERO 0.0
#define ORGHR_ONE 1.0
#define ORGHR_SENTINEL 5.25
#define ORGHR_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "orghr_real_test_template.h"

int main(void) {
    ORGHR_RUN_REAL_TESTS();
    print_test_summary("dorghr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
