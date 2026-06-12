#include "../test_common.h"

extern void dsytd2_(char *uplo, int *n, double *a, int *lda, double *d, double *e, double *tau, int *info);

#define HETD2_LABEL "dsytd2"
#define HETD2_REAL_TYPE double
#define HETD2_CALL dsytd2_
#define HETD2_ASSERT_REAL_EQ ASSERT_EQ_DBL

#include "hetd2_real_test_template.h"

int main(void) {
    HETD2_RUN_REAL_TESTS();
    print_test_summary("dsytd2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}