/* Test for clatdf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <stdio.h>

extern void clatdf_(int *ijob, int *n, float _Complex *z, int *ldz, float _Complex *rhs, float _Complex *rdsum, float _Complex *rdscal, int *ipiv, int *jpiv);

static void test_clatdf_basic(void) {
    TEST_SUITE("clatdf_ basic");
    TEST_CASE("Smoke test n=0 quick-return");
    {
    int ijob = 0;
    int n = 0;
    float _Complex z[1] = {0.0f};
    int ldz = 1;
    float _Complex rhs[1] = {0.0f};
    float _Complex rdsum[1] = {0.0f};
    float _Complex rdscal[1] = {0.0f};
    int ipiv = 0;
    int jpiv = 0;
        clatdf_(&ijob, &n, z, &ldz, rhs, rdsum, rdscal, &ipiv, &jpiv);
    /* BLAS op, verify no crash */
    ASSERT_TRUE(1, "clatdf_ smoke test (n=0)");
    }
}

int main(void) {
    srand(42);
    test_clatdf_basic();
    print_test_summary("clatdf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
