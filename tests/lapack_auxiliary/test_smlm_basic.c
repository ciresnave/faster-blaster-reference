/* Test for smlm_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void smlm_(int *m, int *n, int *k, float *a, int *lda, float *b, int *ldb, float *c, int *ldc);

static void test_smlm_basic(void) {
    TEST_SUITE("smlm_ basic");
    TEST_CASE("computes a 2x2 matrix product in column-major order");
    {
        int m = 2;
        int n = 2;
        int k = 2;
        int lda = 2;
        int ldb = 2;
        int ldc = 2;
        float a[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        float b[4] = {5.0F, 7.0F, 6.0F, 8.0F};
        float c[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        smlm_(&m, &n, &k, a, &lda, b, &ldb, c, &ldc);
        ASSERT_EQ_FLT(c[0], 19.0F, 1e-6F, "product c(0,0)");
        ASSERT_EQ_FLT(c[1], 43.0F, 1e-6F, "product c(1,0)");
        ASSERT_EQ_FLT(c[2], 22.0F, 1e-6F, "product c(0,1)");
        ASSERT_EQ_FLT(c[3], 50.0F, 1e-6F, "product c(1,1)");
    }

    TEST_CASE("non-positive k leaves the output unchanged");
    {
        int m = 2;
        int n = 2;
        int k = 0;
        int lda = 2;
        int ldb = 2;
        int ldc = 2;
        float a[1] = {1.0F};
        float b[1] = {1.0F};
        float c[4] = {9.0F, 8.0F, 7.0F, 6.0F};

        smlm_(&m, &n, &k, a, &lda, b, &ldb, c, &ldc);
        ASSERT_EQ_FLT(c[0], 9.0F, 0.0F, "k zero preserves c[0]");
        ASSERT_EQ_FLT(c[1], 8.0F, 0.0F, "k zero preserves c[1]");
        ASSERT_EQ_FLT(c[2], 7.0F, 0.0F, "k zero preserves c[2]");
        ASSERT_EQ_FLT(c[3], 6.0F, 0.0F, "k zero preserves c[3]");
    }
}

int main(void) {
    srand(42);
    test_smlm_basic();
    print_test_summary("smlm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
