/* Deterministic tests for slascl2_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_slascl2_basic(void) {
    TEST_SUITE("slascl2_ basic");

    TEST_CASE("scales each column and leaves padding rows untouched");
    {
        int m = 2;
        int n = 3;
        int ldx = 3;
        float d[3] = {2.0F, -1.0F, 0.5F};
        float x[9] = {1.0F, 2.0F, 90.0F, 3.0F, 4.0F, 80.0F, 5.0F, 6.0F, 70.0F};

        slascl2_(&m, &n, d, x, &ldx);

        ASSERT_EQ_FLT(x[0], 2.0F, 1.0e-6F, "slascl2_ col 0 row 0");
        ASSERT_EQ_FLT(x[1], 4.0F, 1.0e-6F, "slascl2_ col 0 row 1");
        ASSERT_EQ_FLT(x[2], 90.0F, 0.0F, "slascl2_ col 0 padding");
        ASSERT_EQ_FLT(x[3], -3.0F, 1.0e-6F, "slascl2_ col 1 row 0");
        ASSERT_EQ_FLT(x[4], -4.0F, 1.0e-6F, "slascl2_ col 1 row 1");
        ASSERT_EQ_FLT(x[5], 80.0F, 0.0F, "slascl2_ col 1 padding");
        ASSERT_EQ_FLT(x[6], 2.5F, 1.0e-6F, "slascl2_ col 2 row 0");
        ASSERT_EQ_FLT(x[7], 3.0F, 1.0e-6F, "slascl2_ col 2 row 1");
        ASSERT_EQ_FLT(x[8], 70.0F, 0.0F, "slascl2_ col 2 padding");
    }

    TEST_CASE("zero dimensions leave the matrix unchanged");
    {
        int m = 0;
        int n = 2;
        int ldx = 2;
        float d[2] = {3.0F, 4.0F};
        float x[4] = {7.0F, 8.0F, 9.0F, 10.0F};

        slascl2_(&m, &n, d, x, &ldx);

        ASSERT_EQ_FLT(x[0], 7.0F, 0.0F, "slascl2_ zero m x[0]");
        ASSERT_EQ_FLT(x[1], 8.0F, 0.0F, "slascl2_ zero m x[1]");
        ASSERT_EQ_FLT(x[2], 9.0F, 0.0F, "slascl2_ zero m x[2]");
        ASSERT_EQ_FLT(x[3], 10.0F, 0.0F, "slascl2_ zero m x[3]");
    }
}

int main(void) {
    srand(42);
    test_slascl2_basic();
    print_test_summary("slascl2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
