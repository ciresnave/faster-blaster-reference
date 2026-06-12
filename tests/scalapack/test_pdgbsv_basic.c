#include "../test_common.h"

extern void pdgbsv(int *n, int *kl, int *ku, int *nrhs, double *ab, int *iab, int *jab, int *descab,
                   int *ipiv, double *b, int *ib, int *jb, int *descb, int *info);

#define PGBSV_LABEL "pdgbsv"
#define PGBSV_SCALAR_TYPE double
#define PGBSV_CALL pdgbsv
#define PGBSV_ZERO 0.0
#define PGBSV_TWO 2.0
#define PGBSV_FOUR 4.0
#define PGBSV_EIGHT 8.0
#define PGBSV_SENTINEL (-123.25)
#define PGBSV_ASSERT_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0e-12, (label))

#include "pgbsv_complex_test_template.h"

int main(void) {
    PGBSV_RUN_COMPLEX_TESTS();
    print_test_summary("pdgbsv");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}