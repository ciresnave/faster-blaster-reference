/* Test for dnstb_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dnstb_(int *n, int *kd, double *ab, int *ldab, double *norm);

static void test_dnstb_basic(void) {
    TEST_SUITE("dnstb_ basic");

    TEST_CASE("computes the current band 1-norm estimate");
    {
        int n = 3;
        int kd = 1;
        int ldab = 3;
        double ab[9] = {99.0, 2.0, 1.0, 3.0, 4.0, 5.0, 6.0, 7.0, 99.0};
        double norm = 0.0;

        dnstb_(&n, &kd, ab, &ldab, &norm);
        ASSERT_EQ_DBL(norm, 13.0, 0.0, "band 1-norm");
    }

    TEST_CASE("non-positive n returns zero norm");
    {
        int n = 0;
        int kd = 1;
        int ldab = 1;
        double ab[1] = {8.0};
        double norm = 9.0;

        dnstb_(&n, &kd, ab, &ldab, &norm);
        ASSERT_EQ_DBL(norm, 0.0, 0.0, "zero n norm");
    }
}

int main(void) {
    srand(42);
    test_dnstb_basic();
    print_test_summary("dnstb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
