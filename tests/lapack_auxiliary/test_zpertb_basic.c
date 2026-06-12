/* Test for zpertb_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void zpertb_(const int *m, const int *n, double *a, const int *lda, const double *pert);

static void test_zpertb_basic(void) {
    TEST_SUITE("zpertb_ basic");

    TEST_CASE("adds the perturbation to every interleaved complex entry");
    {
        int m = 2;
        int n = 2;
        int lda = 2;
        double a[8] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0};
        double pert[2] = {0.5, -1.0};

        zpertb_(&m, &n, a, &lda, pert);
        ASSERT_EQ_DBL(a[0], 1.5, 1.0e-12, "entry 0 real");
        ASSERT_EQ_DBL(a[1], 1.0, 1.0e-12, "entry 0 imag");
        ASSERT_EQ_DBL(a[2], 3.5, 1.0e-12, "entry 1 real");
        ASSERT_EQ_DBL(a[3], 3.0, 1.0e-12, "entry 1 imag");
        ASSERT_EQ_DBL(a[6], 7.5, 1.0e-12, "entry 3 real");
        ASSERT_EQ_DBL(a[7], 7.0, 1.0e-12, "entry 3 imag");
    }

    TEST_CASE("non-positive dimensions leave matrix unchanged");
    {
        int m = 0;
        int n = 1;
        int lda = 1;
        double a[2] = {8.0, 9.0};
        double pert[2] = {1.0, 1.0};

        zpertb_(&m, &n, a, &lda, pert);
        ASSERT_EQ_DBL(a[0], 8.0, 0.0, "zero m real");
        ASSERT_EQ_DBL(a[1], 9.0, 0.0, "zero m imag");
    }
}

int main(void) {
    srand(42);
    test_zpertb_basic();
    print_test_summary("zpertb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
