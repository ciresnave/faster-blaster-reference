/* Test for smlr_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void smlr_(int *m, int *n, float *tau, float *v, int *ldv, float *c, int *ldc, float *work);

static void test_smlr_basic(void) {
    TEST_SUITE("smlr_ basic");
    TEST_CASE("applies a right reflector to each row");
    {
        int m = 2;
        int n = 2;
        int ldv = 2;
        int ldc = 2;
        float tau = 2.0F;
        float v[2] = {1.0F, 0.0F};
        float c[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        float work[2] = {0.0F, 0.0F};

        smlr_(&m, &n, &tau, v, &ldv, c, &ldc, work);
        ASSERT_EQ_FLT(c[0], -1.0F, 1e-6F, "right reflector c(0,0)");
        ASSERT_EQ_FLT(c[1], -3.0F, 1e-6F, "right reflector c(1,0)");
        ASSERT_EQ_FLT(c[2], 2.0F, 1e-6F, "right reflector c(0,1)");
        ASSERT_EQ_FLT(c[3], 4.0F, 1e-6F, "right reflector c(1,1)");
    }

    TEST_CASE("zero tau leaves the matrix unchanged");
    {
        int m = 2;
        int n = 2;
        int ldv = 2;
        int ldc = 2;
        float tau = 0.0F;
        float v[2] = {1.0F, 0.0F};
        float c[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        float work[2] = {9.0F, 8.0F};

        smlr_(&m, &n, &tau, v, &ldv, c, &ldc, work);
        ASSERT_EQ_FLT(c[0], 1.0F, 0.0F, "tau zero preserves c(0,0)");
        ASSERT_EQ_FLT(c[1], 3.0F, 0.0F, "tau zero preserves c(1,0)");
        ASSERT_EQ_FLT(c[2], 2.0F, 0.0F, "tau zero preserves c(0,1)");
        ASSERT_EQ_FLT(c[3], 4.0F, 0.0F, "tau zero preserves c(1,1)");
    }
}

int main(void) {
    srand(42);
    test_smlr_basic();
    print_test_summary("smlr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
