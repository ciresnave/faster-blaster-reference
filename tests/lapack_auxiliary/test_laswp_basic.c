#include "../test_common.h"
#include <stdio.h>

extern void slaswp_(const int *n, float *A, const int *lda, const int *k1, const int *k2, const int *ipiv,
                    const int *incx);

static void test_laswp_forward_smoke_is_real(void) {
    TEST_SUITE("laswp legacy");
    TEST_CASE("Forward row swap changes the expected rows");
    {
        int n = 2;
        int lda = 3;
        int k1 = 1;
        int k2 = 2;
        int incx = 1;
        float a[6] = {1.0F, 2.0F, 101.0F, 3.0F, 4.0F, 102.0F};
        int ipiv[2] = {2, 2};

        slaswp_(&n, a, &lda, &k1, &k2, ipiv, &incx);

        ASSERT_EQ_FLT(a[0], 2.0F, 1.0e-6F, "laswp row0 col0");
        ASSERT_EQ_FLT(a[1], 1.0F, 1.0e-6F, "laswp row1 col0");
        ASSERT_EQ_FLT(a[3], 4.0F, 1.0e-6F, "laswp row0 col1");
        ASSERT_EQ_FLT(a[4], 3.0F, 1.0e-6F, "laswp row1 col1");
        ASSERT_EQ_FLT(a[2], 101.0F, 1.0e-6F, "laswp padding col0");
        ASSERT_EQ_FLT(a[5], 102.0F, 1.0e-6F, "laswp padding col1");
    }
}

int main(void) {
    srand(42);
    test_laswp_forward_smoke_is_real();
    print_test_summary("laswp legacy");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
