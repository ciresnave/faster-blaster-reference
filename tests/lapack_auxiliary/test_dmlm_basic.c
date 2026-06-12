/* Test for dmlm_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dmlm_(int *m, int *n, int *k, double *a, int *lda, double *b, int *ldb, double *c, int *ldc);

static void test_dmlm_basic(void) {
    TEST_SUITE("dmlm_ basic");
    TEST_CASE("computes a 2x2 matrix product in column-major order");
    {
        int m = 2;
        int n = 2;
        int k = 2;
        int lda = 2;
        int ldb = 2;
        int ldc = 2;
        double a[4] = {1.0, 3.0, 2.0, 4.0};
        double b[4] = {5.0, 7.0, 6.0, 8.0};
        double c[4] = {0.0, 0.0, 0.0, 0.0};

        dmlm_(&m, &n, &k, a, &lda, b, &ldb, c, &ldc);
        ASSERT_EQ_DBL(c[0], 19.0, 1e-12, "product c(0,0)");
        ASSERT_EQ_DBL(c[1], 43.0, 1e-12, "product c(1,0)");
        ASSERT_EQ_DBL(c[2], 22.0, 1e-12, "product c(0,1)");
        ASSERT_EQ_DBL(c[3], 50.0, 1e-12, "product c(1,1)");
    }

    TEST_CASE("non-positive k leaves the output unchanged");
    {
        int m = 2;
        int n = 2;
        int k = 0;
        int lda = 2;
        int ldb = 2;
        int ldc = 2;
        double a[1] = {1.0};
        double b[1] = {1.0};
        double c[4] = {9.0, 8.0, 7.0, 6.0};

        dmlm_(&m, &n, &k, a, &lda, b, &ldb, c, &ldc);
        ASSERT_EQ_DBL(c[0], 9.0, 0.0, "k zero preserves c[0]");
        ASSERT_EQ_DBL(c[1], 8.0, 0.0, "k zero preserves c[1]");
        ASSERT_EQ_DBL(c[2], 7.0, 0.0, "k zero preserves c[2]");
        ASSERT_EQ_DBL(c[3], 6.0, 0.0, "k zero preserves c[3]");
    }
}

int main(void) {
    srand(42);
    test_dmlm_basic();
    print_test_summary("dmlm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
