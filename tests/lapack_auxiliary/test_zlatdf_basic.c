/* Test for zlatdf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void zlatdf_(int *ijob, int *n, double _Complex *z, int *ldz, double _Complex *rhs, double _Complex *rdsum, double _Complex *rdscal, int *ipiv, int *jpiv);

static void test_zlatdf_basic(void) {
    TEST_SUITE("zlatdf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int ijob = 0;
    int n = 0;
    double _Complex z[1] = {0.0};
    int ldz = 1;
    double _Complex rhs[1] = {0.0};
    double _Complex rdsum[1] = {0.0};
    double _Complex rdscal[1] = {0.0};
    int ipiv = 0;
    int jpiv = 0;
        zlatdf_(&ijob, &n, z, &ldz, rhs, rdsum, rdscal, &ipiv, &jpiv);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "zlatdf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_zlatdf_basic();
    print_test_summary("zlatdf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
