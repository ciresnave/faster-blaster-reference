#include "../test_common.h"

extern void pzgbsv_(int *n, int *kl, int *ku, int *nrhs, double _Complex *ab, int *iab, int *jab, int *descab,
                    int *ipiv, double _Complex *b, int *ib, int *jb, int *descb, int *info);

#define PGBSV_LABEL "pzgbsv"
#define PGBSV_SCALAR_TYPE double _Complex
#define PGBSV_CALL pzgbsv_
#define PGBSV_ZERO (0.0 + (0.0 * _Complex_I))
#define PGBSV_TWO (2.0 + (0.0 * _Complex_I))
#define PGBSV_FOUR (4.0 + (0.0 * _Complex_I))
#define PGBSV_EIGHT (8.0 + (0.0 * _Complex_I))
#define PGBSV_SENTINEL (99.0 + (0.0 * _Complex_I))
#define PGBSV_ASSERT_EQ(actual, expected, label) ASSERT_TRUE(ieee_equal_complex_double((actual), (expected), 1.0E-12), (label))

#include "pgbsv_complex_test_template.h"

int main(void) {
    PGBSV_RUN_COMPLEX_TESTS();
    print_test_summary("pzgbsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
