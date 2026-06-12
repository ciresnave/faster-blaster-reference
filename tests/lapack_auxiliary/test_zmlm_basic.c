/* Test for zmlm_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void zmlm_(const int *m, const int *n, const int *k, const double *a, const int *lda, const double *b, const int *ldb, double *c, const int *ldc);

static void test_zmlm_basic(void) {
    TEST_SUITE("zmlm_ basic");
    TEST_CASE("computes a 1x1 complex product with interleaved storage");
    {
        int m = 1;
        int n = 1;
        int k = 1;
        int lda = 1;
        int ldb = 1;
        int ldc = 1;
        double a[2] = {1.0, 1.0};
        double b[2] = {2.0, -3.0};
        double c[2] = {0.0, 0.0};

        zmlm_(&m, &n, &k, a, &lda, b, &ldb, c, &ldc);
        ASSERT_EQ_DBL(c[0], 5.0, 1e-12, "complex product real");
        ASSERT_EQ_DBL(c[1], -1.0, 1e-12, "complex product imag");
    }

    TEST_CASE("non-positive k leaves the output unchanged");
    {
        int m = 1;
        int n = 1;
        int k = 0;
        int lda = 1;
        int ldb = 1;
        int ldc = 1;
        double a[2] = {1.0, 0.0};
        double b[2] = {1.0, 0.0};
        double c[2] = {9.0, -4.0};

        zmlm_(&m, &n, &k, a, &lda, b, &ldb, c, &ldc);
        ASSERT_EQ_DBL(c[0], 9.0, 0.0, "k zero preserves real part");
        ASSERT_EQ_DBL(c[1], -4.0, 0.0, "k zero preserves imag part");
    }
}

int main(void) {
    srand(42);
    test_zmlm_basic();
    print_test_summary("zmlm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
