#include "../test_common.h"

extern void slauu2_(char *uplo, int *n, float *a, int *lda, int *info);

#define LAUU2_LABEL "slauu2"
#define LAUU2_SCALAR_TYPE float
#define LAUU2_CALL slauu2_
#define LAUU2_VALUE(value) ((float)(value))
#define LAUU2_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "lauu2_real_test_template.h"

int main(void) {
    LAUU2_RUN_REAL_TESTS();
    print_test_summary("slauu2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
