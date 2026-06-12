#include "../test_common.h"
#include <blas_reference.h>

#define ORGHR_LABEL "sorghr"
#define ORGHR_SCALAR_TYPE float
#define ORGHR_CALL sorghr_
#define ORGHR_ZERO 0.0F
#define ORGHR_ONE 1.0F
#define ORGHR_SENTINEL 5.25F
#define ORGHR_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "orghr_real_test_template.h"

int main(void) {
    ORGHR_RUN_REAL_TESTS();
    print_test_summary("sorghr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
