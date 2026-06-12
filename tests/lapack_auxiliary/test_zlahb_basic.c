/* Test for zlahb_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void zlahb_(const int *n, const int *kd, double *ab, const int *ldab);

static void test_zlahb_basic(void) {
    TEST_SUITE("zlahb_ basic");

    TEST_CASE("zeros the imaginary part of each stored diagonal entry");
    {
        int n = 3;
        int kd = 1;
        int ldab = 3;
        double ab[18] = {9.0, 8.0, 7.0, 6.0, 5.0, 4.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 7.0, 6.0, 5.0, 4.0, 3.0};

        zlahb_(&n, &kd, ab, &ldab);
        ASSERT_EQ_DBL(ab[3], 0.0, 0.0, "diag 0 imag");
        ASSERT_EQ_DBL(ab[9], 0.0, 0.0, "diag 1 imag");
        ASSERT_EQ_DBL(ab[15], 0.0, 0.0, "diag 2 imag");
        ASSERT_EQ_DBL(ab[1], 8.0, 0.0, "off-diagonal imag preserved");
        ASSERT_EQ_DBL(ab[0], 9.0, 0.0, "off-diagonal real preserved");
    }

    TEST_CASE("zero size leaves storage unchanged");
    {
        int n = 0;
        int kd = 0;
        int ldab = 1;
        double ab[2] = {8.0, 9.0};

        zlahb_(&n, &kd, ab, &ldab);
        ASSERT_EQ_DBL(ab[0], 8.0, 0.0, "quick return real");
        ASSERT_EQ_DBL(ab[1], 9.0, 0.0, "quick return imag");
    }
}

int main(void) {
    srand(42);
    test_zlahb_basic();
    print_test_summary("zlahb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
