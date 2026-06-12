/* Deterministic tests for cwilk_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_cwilk_basic(void) {
    TEST_SUITE("cwilk_ basic");

    TEST_CASE("Rejects invalid side and dimensions");
    {
        char side = 'N';
        char uvs = 'N';
        int m = 2;
        int n = 1;
        int info = 0;
        float _Complex c[4] = {4.0F, 2.0F, 1.0F, 3.0F};
        float _Complex v[4] = {0.0F};
        float _Complex pivot[1] = {0.0F};

        cwilk_(&side, &uvs, &m, &n, c, v, pivot, &info);
        ASSERT_EQ_INT(info, -1, "cwilk_ rejects invalid side");

        side = 'L';
        m = 1;
        info = 0;
        cwilk_(&side, &uvs, &m, &n, c, v, pivot, &info);
        ASSERT_EQ_INT(info, -3, "cwilk_ rejects m < 2");

        m = 2;
        n = 0;
        info = 0;
        cwilk_(&side, &uvs, &m, &n, c, v, pivot, &info);
        ASSERT_EQ_INT(info, -4, "cwilk_ rejects n < 1");
    }

    TEST_CASE("Computes complex Wilkinson shift from trailing 2x2 block");
    {
        char side = 'L';
        char uvs = 'N';
        int m = 2;
        int n = 1;
        int info = -1;
        float _Complex c[4] = {4.0F, 2.0F, 1.0F, 3.0F};
        float _Complex v[4] = {0.0F};
        float _Complex pivot[1] = {0.0F};

        cwilk_(&side, &uvs, &m, &n, c, v, pivot, &info);
        ASSERT_EQ_INT(info, 0, "cwilk_ accepts a valid 2x2 block");
        ASSERT_EQ_FLT(crealf(pivot[0]), 2.0F, 1.0e-6F, "cwilk_ chooses the eigenvalue nearest the trailing diagonal");
        ASSERT_EQ_FLT(cimagf(pivot[0]), 0.0F, 1.0e-6F, "cwilk_ keeps the shift purely real for a real block");
    }
}

int main(void) {
    test_cwilk_basic();
    print_test_summary("cwilk_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
