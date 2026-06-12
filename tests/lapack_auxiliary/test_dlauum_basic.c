#include "../test_common.h"

extern void dlauum_(char *uplo, int *n, double *a, int *lda, int *info);

#define LAUUM_LABEL "dlauum"
#define LAUUM_SCALAR_TYPE double
#define LAUUM_CALL dlauum_
#define LAUUM_VALUE(value) ((double)(value))
#define LAUUM_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "lauum_real_test_template.h"

int main(void) {
    LAUUM_RUN_REAL_TESTS();
    print_test_summary("dlauum_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
