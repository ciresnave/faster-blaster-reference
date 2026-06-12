/* Test for slactx_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void slactx_(int *n, float *a, int *lda, float *d, float *b, int *ldb, int *info);

static void test_slactx_basic(void) {
    TEST_SUITE("slactx_ basic");

    TEST_CASE("applies symmetric scaling from d into b");
    {
        int n = 2;
        int lda = 2;
        int ldb = 2;
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float d[2] = {2.0F, 4.0F};
        float b[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        int info = -1;

        slactx_(&n, a, &lda, d, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_FLT(b[0], 1.0F, 1.0e-6F, "b(0,0)");
        ASSERT_EQ_FLT(b[1], 4.0F, 1.0e-6F, "b(1,0)");
        ASSERT_EQ_FLT(b[2], 1.5F, 1.0e-6F, "b(0,1)");
        ASSERT_EQ_FLT(b[3], 4.0F, 1.0e-6F, "b(1,1)");
    }

    TEST_CASE("invalid leading dimensions report errors");
    {
        int n = 2;
        int lda = 1;
        int ldb = 2;
        float a[4] = {0.0F};
        float d[2] = {1.0F, 1.0F};
        float b[4] = {0.0F};
        int info = 0;

        slactx_(&n, a, &lda, d, b, &ldb, &info);
        ASSERT_EQ_INT(info, -3, "invalid lda info");

        lda = 2;
        ldb = 1;
        info = 0;
        slactx_(&n, a, &lda, d, b, &ldb, &info);
        ASSERT_EQ_INT(info, -6, "invalid ldb info");
    }
}

int main(void) {
    srand(42);
    test_slactx_basic();
    print_test_summary("slactx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
