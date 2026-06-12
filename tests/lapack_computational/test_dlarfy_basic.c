/* Test for dlarfy_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_dlarfy_basic(void) {
    TEST_SUITE("dlarfy_ basic");

    TEST_CASE("nonpositive n is a no-op");
    {
        char uplo = 'X';
        int n = -1;
        int incv = 1;
        int ldc = 0;
        int info = -1;
        double v[1] = {1.0};
        double tau = 0.5;
        double c[2] = {9.0, 8.0};
        double work[2] = {7.0, 6.0};

        dlarfy_(&uplo, &n, v, &incv, &tau, c, &ldc, work, &info);

        ASSERT_EQ_INT(0, info, "dlarfy_ negative n info");
        ASSERT_EQ_DBL(c[0], 9.0, 0.0, "dlarfy_ negative n preserves c[0]");
        ASSERT_EQ_DBL(c[1], 8.0, 0.0, "dlarfy_ negative n preserves c[1]");
        ASSERT_EQ_DBL(work[0], 7.0, 0.0, "dlarfy_ negative n preserves work[0]");

        n = 0;
        info = -1;
        dlarfy_(&uplo, &n, v, &incv, &tau, c, &ldc, work, &info);

        ASSERT_EQ_INT(0, info, "dlarfy_ zero n info");
        ASSERT_EQ_DBL(c[0], 9.0, 0.0, "dlarfy_ zero n preserves c[0]");
        ASSERT_EQ_DBL(c[1], 8.0, 0.0, "dlarfy_ zero n preserves c[1]");
    }

    TEST_CASE("rejects ldc smaller than n");
    {
        char uplo = 'U';
        int n = 2;
        int incv = 1;
        int ldc = 1;
        int info = 0;
        double v[2] = {1.0, 2.0};
        double tau = 0.5;
        double c[2] = {9.0, 9.0};
        double work[2] = {0.0, 0.0};

        dlarfy_(&uplo, &n, v, &incv, &tau, c, &ldc, work, &info);

        ASSERT_EQ_INT(-7, info, "dlarfy_ reports invalid ldc");
        ASSERT_EQ_DBL(c[0], 9.0, 0.0, "dlarfy_ leaves output untouched after ldc error");
        ASSERT_EQ_DBL(c[1], 9.0, 0.0, "dlarfy_ leaves trailing output untouched after ldc error");
    }

    TEST_CASE("tau zero leaves the matrix unchanged");
    {
        char uplo = 'L';
        int n = 2;
        int incv = 1;
        int ldc = 2;
        int info = -1;
        double v[2] = {1.0, 2.0};
        double tau = 0.0;
        double c[4] = {1.0, 2.0, 3.0, 4.0};
        double work[2] = {7.0, 8.0};
        const double expected[4] = {1.0, 2.0, 3.0, 4.0};

        dlarfy_(&uplo, &n, v, &incv, &tau, c, &ldc, work, &info);

        ASSERT_EQ_INT(0, info, "dlarfy_ tau-zero case succeeds");
        ASSERT_TRUE(compare_double_array(c, expected, 4, 0.0), "dlarfy_ tau-zero case preserves the matrix");
    }

    TEST_CASE("scales each entry by one minus two tau v_i v_j");
    {
        char uplo = 'U';
        int n = 2;
        int incv = 2;
        int ldc = 2;
        int info = -1;
        double v[4] = {1.0, 99.0, 2.0, 88.0};
        double tau = 0.5;
        double c[4] = {1.0, 2.0, 3.0, 4.0};
        double work[2] = {0.0, 0.0};
        const double expected[4] = {0.0, -2.0, -3.0, -12.0};

        dlarfy_(&uplo, &n, v, &incv, &tau, c, &ldc, work, &info);

        ASSERT_EQ_INT(0, info, "dlarfy_ scaled case succeeds");
        ASSERT_TRUE(compare_double_array(c, expected, 4, 1.0E-12), "dlarfy_ applies the live elementwise scaling rule");
    }
}

int main(void) {
    srand(42);
    test_dlarfy_basic();
    print_test_summary("dlarfy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
