/* Deterministic tests for ccycl_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_ccycl_basic(void) {
    TEST_SUITE("ccycl_ basic");

    TEST_CASE("Rejects invalid dimensions and lda");
    {
        int m = -1;
        int n = 1;
        int lda = 1;
        int shift = 0;
        int info = 0;
        float _Complex a[2] = {1.0F, 2.0F};

        ccycl_(&m, &n, a, &lda, &shift, &info);
        ASSERT_EQ_INT(info, -1, "ccycl_ rejects negative m");

        m = 2;
        n = -1;
        info = 0;
        ccycl_(&m, &n, a, &lda, &shift, &info);
        ASSERT_EQ_INT(info, -2, "ccycl_ rejects negative n");

        n = 1;
        lda = 1;
        info = 0;
        ccycl_(&m, &n, a, &lda, &shift, &info);
        ASSERT_EQ_INT(info, -4, "ccycl_ rejects lda < m");
    }

    TEST_CASE("Rotates a 2x1 complex column by the requested shift");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        int shift = 1;
        int info = -1;
        float _Complex a[2] = {1.0F + (0.5F * _Complex_I), 2.0F - (0.25F * _Complex_I)};

        ccycl_(&m, &n, a, &lda, &shift, &info);
        ASSERT_EQ_INT(info, 0, "ccycl_ accepts a valid 2x1 input");
        ASSERT_EQ_FLT(crealf(a[0]), 2.0F, 1.0e-6F, "ccycl_ rotates the first entry real part");
        ASSERT_EQ_FLT(cimagf(a[0]), -0.25F, 1.0e-6F, "ccycl_ rotates the first entry imag part");
        ASSERT_EQ_FLT(crealf(a[1]), 1.0F, 1.0e-6F, "ccycl_ rotates the second entry real part");
        ASSERT_EQ_FLT(cimagf(a[1]), 0.5F, 1.0e-6F, "ccycl_ rotates the second entry imag part");
    }
}

int main(void) {
    test_ccycl_basic();
    print_test_summary("ccycl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
