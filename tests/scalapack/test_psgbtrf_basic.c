#include "../test_common.h"

extern void psgbtrf(int *n, int *kl, int *ku, float *ab, int *iab, int *jab, int *descab, int *ipiv,
                    int *info);

#define PGBTRF_LABEL "psgbtrf"
#define PGBTRF_SCALAR_TYPE float
#define PGBTRF_CALL psgbtrf
#define PGBTRF_FOUR 4.0f
#define PGBTRF_SENTINEL (-123.25f)
#define PGBTRF_ASSERT_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-5f, (label))

#include "pgbtrf_complex_test_template.h"

int main(void) {
    PGBTRF_RUN_COMPLEX_TESTS();
    print_test_summary("psgbtrf");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}