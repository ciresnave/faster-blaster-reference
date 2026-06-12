/* Test for zmlr_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void zmlr_(int *m, int *n, double *tau_re, double *tau_im, double *v, int *ldv, double *c, int *ldc);

static void test_zmlr_basic(void) {
    TEST_SUITE("zmlr_ basic");
    TEST_CASE("applies a complex right reflector with interleaved storage");
    {
        int m = 2;
        int n = 2;
        int ldv = 2;
        int ldc = 2;
        double tau_re = 2.0;
        double tau_im = 0.0;
        double v[4] = {1.0, 0.0, 0.0, 0.0};
        double c[8] = {1.0, 0.0, 3.0, 0.0, 2.0, 0.0, 4.0, 0.0};

        zmlr_(&m, &n, &tau_re, &tau_im, v, &ldv, c, &ldc);
        ASSERT_EQ_DBL(c[0], -1.0, 1e-12, "right reflector c(0,0) real");
        ASSERT_EQ_DBL(c[1], 0.0, 1e-12, "right reflector c(0,0) imag");
        ASSERT_EQ_DBL(c[2], -3.0, 1e-12, "right reflector c(1,0) real");
        ASSERT_EQ_DBL(c[3], 0.0, 1e-12, "right reflector c(1,0) imag");
        ASSERT_EQ_DBL(c[4], 2.0, 1e-12, "right reflector c(0,1) real");
        ASSERT_EQ_DBL(c[5], 0.0, 1e-12, "right reflector c(0,1) imag");
        ASSERT_EQ_DBL(c[6], 4.0, 1e-12, "right reflector c(1,1) real");
        ASSERT_EQ_DBL(c[7], 0.0, 1e-12, "right reflector c(1,1) imag");
    }

    TEST_CASE("zero complex tau leaves the matrix unchanged");
    {
        int m = 2;
        int n = 2;
        int ldv = 2;
        int ldc = 2;
        double tau_re = 0.0;
        double tau_im = 0.0;
        double v[4] = {1.0, 0.0, 0.0, 0.0};
        double c[8] = {1.0, 0.0, 3.0, 0.0, 2.0, 0.0, 4.0, 0.0};

        zmlr_(&m, &n, &tau_re, &tau_im, v, &ldv, c, &ldc);
        ASSERT_EQ_DBL(c[0], 1.0, 0.0, "tau zero preserves c(0,0)");
        ASSERT_EQ_DBL(c[2], 3.0, 0.0, "tau zero preserves c(1,0)");
        ASSERT_EQ_DBL(c[4], 2.0, 0.0, "tau zero preserves c(0,1)");
        ASSERT_EQ_DBL(c[6], 4.0, 0.0, "tau zero preserves c(1,1)");
    }
}

int main(void) {
    srand(42);
    test_zmlr_basic();
    print_test_summary("zmlr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
