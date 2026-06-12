#include "../test_common.h"

extern void psgbsv(int *n, int *kl, int *ku, int *nrhs, float *ab, int *iab, int *jab, int *descab,
                   int *ipiv, float *b, int *ib, int *jb, int *descb, int *info);

#define PGBSV_LABEL "psgbsv"
#define PGBSV_SCALAR_TYPE float
#define PGBSV_CALL psgbsv
#define PGBSV_ZERO 0.0f
#define PGBSV_TWO 2.0f
#define PGBSV_FOUR 4.0f
#define PGBSV_EIGHT 8.0f
#define PGBSV_SENTINEL (-123.25f)
#define PGBSV_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5f, (label))

#include "pgbsv_complex_test_template.h"

int main(void) {
    PGBSV_RUN_COMPLEX_TESTS();
    print_test_summary("psgbsv");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}