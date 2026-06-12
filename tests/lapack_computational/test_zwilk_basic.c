/* Deterministic tests for zwilk_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_zwilk_basic(void) {
    TEST_SUITE("zwilk_ basic");

    TEST_CASE("Rejects invalid side and dimensions");
    {
        char side = 'N';
        char uvs = 'N';
        int m = 2;
        int n = 1;
        int info = 0;
        double _Complex c[4] = {4.0, 2.0, 1.0, 3.0};
        double _Complex v[4] = {0.0};
        double _Complex pivot[1] = {0.0};

        zwilk_(&side, &uvs, &m, &n, c, v, pivot, &info);
        ASSERT_EQ_INT(info, -1, "zwilk_ rejects invalid side");

        side = 'L';
        m = 1;
        info = 0;
        zwilk_(&side, &uvs, &m, &n, c, v, pivot, &info);
        ASSERT_EQ_INT(info, -3, "zwilk_ rejects m < 2");

        m = 2;
        n = 0;
        info = 0;
        zwilk_(&side, &uvs, &m, &n, c, v, pivot, &info);
        ASSERT_EQ_INT(info, -4, "zwilk_ rejects n < 1");
    }

    TEST_CASE("Computes complex Wilkinson shift from trailing 2x2 block");
    {
        char side = 'L';
        char uvs = 'N';
        int m = 2;
        int n = 1;
        int info = -1;
        double _Complex c[4] = {4.0, 2.0, 1.0, 3.0};
        double _Complex v[4] = {0.0};
        double _Complex pivot[1] = {0.0};

        zwilk_(&side, &uvs, &m, &n, c, v, pivot, &info);
        ASSERT_EQ_INT(info, 0, "zwilk_ accepts a valid 2x2 block");
        ASSERT_EQ_DBL(creal(pivot[0]), 2.0, 1.0e-12, "zwilk_ chooses the eigenvalue nearest the trailing diagonal");
        ASSERT_EQ_DBL(cimag(pivot[0]), 0.0, 1.0e-12, "zwilk_ keeps the shift purely real for a real block");
    }
}

int main(void) {
    test_zwilk_basic();
    print_test_summary("zwilk_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
