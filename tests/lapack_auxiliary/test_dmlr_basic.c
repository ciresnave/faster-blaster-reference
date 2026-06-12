/* Test for dmlr_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dmlr_(int *m, int *n, double *tau, double *v, int *ldv, double *c, int *ldc, double *work);

static void test_dmlr_basic(void) {
    TEST_SUITE("dmlr_ basic");
    TEST_CASE("applies a right reflector to each row");
    {
        int m = 2;
        int n = 2;
        int ldv = 2;
        int ldc = 2;
        double tau = 2.0;
        double v[2] = {1.0, 0.0};
        double c[4] = {1.0, 3.0, 2.0, 4.0};
        double work[2] = {0.0, 0.0};

        dmlr_(&m, &n, &tau, v, &ldv, c, &ldc, work);
        ASSERT_EQ_DBL(c[0], -1.0, 1e-12, "right reflector c(0,0)");
        ASSERT_EQ_DBL(c[1], -3.0, 1e-12, "right reflector c(1,0)");
        ASSERT_EQ_DBL(c[2], 2.0, 1e-12, "right reflector c(0,1)");
        ASSERT_EQ_DBL(c[3], 4.0, 1e-12, "right reflector c(1,1)");
    }

    TEST_CASE("zero tau leaves the matrix unchanged");
    {
        int m = 2;
        int n = 2;
        int ldv = 2;
        int ldc = 2;
        double tau = 0.0;
        double v[2] = {1.0, 0.0};
        double c[4] = {1.0, 3.0, 2.0, 4.0};
        double work[2] = {9.0, 8.0};

        dmlr_(&m, &n, &tau, v, &ldv, c, &ldc, work);
        ASSERT_EQ_DBL(c[0], 1.0, 0.0, "tau zero preserves c(0,0)");
        ASSERT_EQ_DBL(c[1], 3.0, 0.0, "tau zero preserves c(1,0)");
        ASSERT_EQ_DBL(c[2], 2.0, 0.0, "tau zero preserves c(0,1)");
        ASSERT_EQ_DBL(c[3], 4.0, 0.0, "tau zero preserves c(1,1)");
    }
}

int main(void) {
    srand(42);
    test_dmlr_basic();
    print_test_summary("dmlr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
