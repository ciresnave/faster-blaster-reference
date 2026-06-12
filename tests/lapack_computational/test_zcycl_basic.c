/* Deterministic tests for zcycl_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_zcycl_basic(void) {
    TEST_SUITE("zcycl_ basic");

    TEST_CASE("Rejects invalid dimensions and lda");
    {
        int m = -1;
        int n = 1;
        int lda = 1;
        int shift = 0;
        int info = 0;
        double _Complex a[2] = {1.0, 2.0};

        zcycl_(&m, &n, a, &lda, &shift, &info);
        ASSERT_EQ_INT(info, -1, "zcycl_ rejects negative m");

        m = 2;
        n = -1;
        info = 0;
        zcycl_(&m, &n, a, &lda, &shift, &info);
        ASSERT_EQ_INT(info, -2, "zcycl_ rejects negative n");

        n = 1;
        lda = 1;
        info = 0;
        zcycl_(&m, &n, a, &lda, &shift, &info);
        ASSERT_EQ_INT(info, -4, "zcycl_ rejects lda < m");
    }

    TEST_CASE("Rotates a 2x1 complex column by the requested shift");
    {
        int m = 2;
        int n = 1;
        int lda = 2;
        int shift = 1;
        int info = -1;
        double _Complex a[2] = {1.0 + (0.5 * _Complex_I), 2.0 - (0.25 * _Complex_I)};

        zcycl_(&m, &n, a, &lda, &shift, &info);
        ASSERT_EQ_INT(info, 0, "zcycl_ accepts a valid 2x1 input");
        ASSERT_EQ_DBL(creal(a[0]), 2.0, 1.0e-12, "zcycl_ rotates the first entry real part");
        ASSERT_EQ_DBL(cimag(a[0]), -0.25, 1.0e-12, "zcycl_ rotates the first entry imag part");
        ASSERT_EQ_DBL(creal(a[1]), 1.0, 1.0e-12, "zcycl_ rotates the second entry real part");
        ASSERT_EQ_DBL(cimag(a[1]), 0.5, 1.0e-12, "zcycl_ rotates the second entry imag part");
    }
}

int main(void) {
    test_zcycl_basic();
    print_test_summary("zcycl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
