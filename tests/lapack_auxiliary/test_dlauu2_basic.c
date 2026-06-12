#include "../test_common.h"

extern void dlauu2_(char *uplo, int *n, double *a, int *lda, int *info);

#define LAUU2_LABEL "dlauu2"
#define LAUU2_SCALAR_TYPE double
#define LAUU2_CALL dlauu2_
#define LAUU2_VALUE(value) ((double)(value))
#define LAUU2_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "lauu2_real_test_template.h"

int main(void) {
    LAUU2_RUN_REAL_TESTS();
    print_test_summary("dlauu2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
