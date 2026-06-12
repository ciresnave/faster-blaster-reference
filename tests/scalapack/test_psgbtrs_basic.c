#include "../test_common.h"

extern void psgbtrs(const char *trans, int *n, int *kl, int *ku, int *nrhs, float *ab, int *iab, int *jab,
                    int *descab, int *ipiv, float *b, int *ib, int *jb, int *descb, int *info);

#define PGBTRS_LABEL "psgbtrs"
#define PGBTRS_SCALAR_TYPE float
#define PGBTRS_CALL psgbtrs
#define PGBTRS_TWO 2.0f
#define PGBTRS_FOUR 4.0f
#define PGBTRS_EIGHT 8.0f
#define PGBTRS_SENTINEL (-123.25f)
#define PGBTRS_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5f, (label))

#include "pgbtrs_complex_test_template.h"

int main(void) {
    PGBTRS_RUN_COMPLEX_TESTS();
    print_test_summary("psgbtrs");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}