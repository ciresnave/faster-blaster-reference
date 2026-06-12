/* Test for dlactx_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dlactx_(int *n, double *a, int *lda, double *d, double *b, int *ldb, int *info);

static void test_dlactx_basic(void) {
    TEST_SUITE("dlactx_ basic");

    TEST_CASE("applies symmetric scaling from d into b");
    {
        int n = 2;
        int lda = 2;
        int ldb = 2;
        double a[4] = {1.0, 2.0, 3.0, 4.0};
        double d[2] = {2.0, 4.0};
        double b[4] = {0.0, 0.0, 0.0, 0.0};
        int info = -1;

        dlactx_(&n, a, &lda, d, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_DBL(b[0], 1.0, 1.0e-12, "b(0,0)");
        ASSERT_EQ_DBL(b[1], 4.0, 1.0e-12, "b(1,0)");
        ASSERT_EQ_DBL(b[2], 1.5, 1.0e-12, "b(0,1)");
        ASSERT_EQ_DBL(b[3], 4.0, 1.0e-12, "b(1,1)");
    }

    TEST_CASE("invalid leading dimensions report errors");
    {
        int n = 2;
        int lda = 1;
        int ldb = 2;
        double a[4] = {0.0};
        double d[2] = {1.0, 1.0};
        double b[4] = {0.0};
        int info = 0;

        dlactx_(&n, a, &lda, d, b, &ldb, &info);
        ASSERT_EQ_INT(info, -3, "invalid lda info");

        lda = 2;
        ldb = 1;
        info = 0;
        dlactx_(&n, a, &lda, d, b, &ldb, &info);
        ASSERT_EQ_INT(info, -6, "invalid ldb info");
    }
}

int main(void) {
    srand(42);
    test_dlactx_basic();
    print_test_summary("dlactx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
