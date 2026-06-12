
#include "../test_common.h"

extern void shetd2_(char *uplo, int *n, float *a, int *lda, float *d, float *e, float *tau, int *info);

#define HETD2_LABEL "shetd2"
#define HETD2_REAL_TYPE float
#define HETD2_CALL shetd2_
#define HETD2_ASSERT_REAL_EQ ASSERT_EQ_FLT

#include "hetd2_real_test_template.h"

int main(void) {
    HETD2_RUN_REAL_TESTS();
    print_test_summary("shetd2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
