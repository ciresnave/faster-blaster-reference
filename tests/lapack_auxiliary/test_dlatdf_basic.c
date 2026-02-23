/* Test for dlatdf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void dlatdf_(int *ijob, int *n, double *z, int *ldz, double *rhs, double *rdsum, double *rdscal, int *ipiv, int *jpiv);

static void test_dlatdf_basic(void) {
    TEST_SUITE("dlatdf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int ijob = 0;
    int n = 0;
    double z[1] = {0.0};
    int ldz = 1;
    double rhs[1] = {0.0};
    double rdsum[1] = {0.0};
    double rdscal[1] = {0.0};
    int ipiv = 0;
    int jpiv = 0;
        dlatdf_(&ijob, &n, z, &ldz, rhs, rdsum, rdscal, &ipiv, &jpiv);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "dlatdf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_dlatdf_basic();
    print_test_summary("dlatdf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
