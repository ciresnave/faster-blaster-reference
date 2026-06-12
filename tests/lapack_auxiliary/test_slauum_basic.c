#include "../test_common.h"

extern void slauum_(char *uplo, int *n, float *a, int *lda, int *info);

#define LAUUM_LABEL "slauum"
#define LAUUM_SCALAR_TYPE float
#define LAUUM_CALL slauum_
#define LAUUM_VALUE(value) ((float)(value))
#define LAUUM_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5F, (label))

#include "lauum_real_test_template.h"

int main(void) {
    LAUUM_RUN_REAL_TESTS();
    print_test_summary("slauum_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
