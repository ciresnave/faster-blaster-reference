/* Test for slatdf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void slatdf_(int *ijob, int *n, float *z, int *ldz, float *rhs, float *rdsum, float *rdscal, int *ipiv, int *jpiv);

static void test_slatdf_basic(void) {
    TEST_SUITE("slatdf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int ijob = 0;
    int n = 0;
    float z[1] = {0.0f};
    int ldz = 1;
    float rhs[1] = {0.0f};
    float rdsum[1] = {0.0f};
    float rdscal[1] = {0.0f};
    int ipiv = 0;
    int jpiv = 0;
        slatdf_(&ijob, &n, z, &ldz, rhs, rdsum, rdscal, &ipiv, &jpiv);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "slatdf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_slatdf_basic();
    print_test_summary("slatdf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
