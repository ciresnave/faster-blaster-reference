/* Test for slarfy_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_slarfy_basic(void) {
    TEST_SUITE("slarfy_ basic");

    TEST_CASE("nonpositive n is a no-op");
    {
        char uplo = 'X';
        int n = -1;
        int incv = 1;
        int ldc = 0;
        int info = -1;
        float v[1] = {1.0F};
        float tau = 0.5F;
        float c[2] = {9.0F, 8.0F};
        float work[2] = {7.0F, 6.0F};

        slarfy_(&uplo, &n, v, &incv, &tau, c, &ldc, work, &info);

        ASSERT_EQ_INT(0, info, "slarfy_ negative n info");
        ASSERT_EQ_FLT(c[0], 9.0F, 0.0F, "slarfy_ negative n preserves c[0]");
        ASSERT_EQ_FLT(c[1], 8.0F, 0.0F, "slarfy_ negative n preserves c[1]");
        ASSERT_EQ_FLT(work[0], 7.0F, 0.0F, "slarfy_ negative n preserves work[0]");

        n = 0;
        info = -1;
        slarfy_(&uplo, &n, v, &incv, &tau, c, &ldc, work, &info);

        ASSERT_EQ_INT(0, info, "slarfy_ zero n info");
        ASSERT_EQ_FLT(c[0], 9.0F, 0.0F, "slarfy_ zero n preserves c[0]");
        ASSERT_EQ_FLT(c[1], 8.0F, 0.0F, "slarfy_ zero n preserves c[1]");
    }

    TEST_CASE("rejects ldc smaller than n");
    {
        char uplo = 'U';
        int n = 2;
        int incv = 1;
        int ldc = 1;
        int info = 0;
        float v[2] = {1.0F, 2.0F};
        float tau = 0.5F;
        float c[2] = {9.0F, 9.0F};
        float work[2] = {0.0F, 0.0F};

        slarfy_(&uplo, &n, v, &incv, &tau, c, &ldc, work, &info);

        ASSERT_EQ_INT(-7, info, "slarfy_ reports invalid ldc");
        ASSERT_EQ_FLT(c[0], 9.0F, 0.0F, "slarfy_ leaves output untouched after ldc error");
        ASSERT_EQ_FLT(c[1], 9.0F, 0.0F, "slarfy_ leaves trailing output untouched after ldc error");
    }

    TEST_CASE("tau zero leaves the matrix unchanged");
    {
        char uplo = 'L';
        int n = 2;
        int incv = 1;
        int ldc = 2;
        int info = -1;
        float v[2] = {1.0F, 2.0F};
        float tau = 0.0F;
        float c[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float work[2] = {7.0F, 8.0F};
        const float expected[4] = {1.0F, 2.0F, 3.0F, 4.0F};

        slarfy_(&uplo, &n, v, &incv, &tau, c, &ldc, work, &info);

        ASSERT_EQ_INT(0, info, "slarfy_ tau-zero case succeeds");
        ASSERT_TRUE(compare_float_array(c, expected, 4, 0.0F), "slarfy_ tau-zero case preserves the matrix");
    }

    TEST_CASE("scales each entry by one minus two tau v_i v_j");
    {
        char uplo = 'U';
        int n = 2;
        int incv = 2;
        int ldc = 2;
        int info = -1;
        float v[4] = {1.0F, 99.0F, 2.0F, 88.0F};
        float tau = 0.5F;
        float c[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float work[2] = {0.0F, 0.0F};
        const float expected[4] = {0.0F, -2.0F, -3.0F, -12.0F};

        slarfy_(&uplo, &n, v, &incv, &tau, c, &ldc, work, &info);

        ASSERT_EQ_INT(0, info, "slarfy_ scaled case succeeds");
        ASSERT_TRUE(compare_float_array(c, expected, 4, 1.0E-6F), "slarfy_ applies the live elementwise scaling rule");
    }
}

int main(void) {
    srand(42);
    test_slarfy_basic();
    print_test_summary("slarfy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
