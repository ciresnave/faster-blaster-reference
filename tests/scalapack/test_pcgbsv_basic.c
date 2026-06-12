#include "../test_common.h"

extern void pcgbsv_(int *n, int *kl, int *ku, int *nrhs, float _Complex *ab, int *iab, int *jab, int *descab,
                    int *ipiv, float _Complex *b, int *ib, int *jb, int *descb, int *info);

#define PGBSV_LABEL "pcgbsv"
#define PGBSV_SCALAR_TYPE float _Complex
#define PGBSV_CALL pcgbsv_
#define PGBSV_ZERO (0.0F + (0.0F * _Complex_I))
#define PGBSV_TWO (2.0F + (0.0F * _Complex_I))
#define PGBSV_FOUR (4.0F + (0.0F * _Complex_I))
#define PGBSV_EIGHT (8.0F + (0.0F * _Complex_I))
#define PGBSV_SENTINEL (99.0F + (0.0F * _Complex_I))
#define PGBSV_ASSERT_EQ(actual, expected, label) ASSERT_TRUE(ieee_equal_complex_float((actual), (expected), 1.0E-6F), (label))

#include "pgbsv_complex_test_template.h"

int main(void) {
    PGBSV_RUN_COMPLEX_TESTS();
    print_test_summary("pcgbsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
