/* Deterministic tests for dlascl2_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dlascl2_basic(void) {
    TEST_SUITE("dlascl2_ basic");

    TEST_CASE("scales each column and leaves padding rows untouched");
    {
        int m = 2;
        int n = 3;
        int ldx = 3;
        double d[3] = {2.0, -1.0, 0.5};
        double x[9] = {1.0, 2.0, 90.0, 3.0, 4.0, 80.0, 5.0, 6.0, 70.0};

        dlascl2_(&m, &n, d, x, &ldx);

        ASSERT_EQ_DBL(x[0], 2.0, 1.0e-12, "dlascl2_ col 0 row 0");
        ASSERT_EQ_DBL(x[1], 4.0, 1.0e-12, "dlascl2_ col 0 row 1");
        ASSERT_EQ_DBL(x[2], 90.0, 0.0, "dlascl2_ col 0 padding");
        ASSERT_EQ_DBL(x[3], -3.0, 1.0e-12, "dlascl2_ col 1 row 0");
        ASSERT_EQ_DBL(x[4], -4.0, 1.0e-12, "dlascl2_ col 1 row 1");
        ASSERT_EQ_DBL(x[5], 80.0, 0.0, "dlascl2_ col 1 padding");
        ASSERT_EQ_DBL(x[6], 2.5, 1.0e-12, "dlascl2_ col 2 row 0");
        ASSERT_EQ_DBL(x[7], 3.0, 1.0e-12, "dlascl2_ col 2 row 1");
        ASSERT_EQ_DBL(x[8], 70.0, 0.0, "dlascl2_ col 2 padding");
    }

    TEST_CASE("zero dimensions leave the matrix unchanged");
    {
        int m = 0;
        int n = 2;
        int ldx = 2;
        double d[2] = {3.0, 4.0};
        double x[4] = {7.0, 8.0, 9.0, 10.0};

        dlascl2_(&m, &n, d, x, &ldx);

        ASSERT_EQ_DBL(x[0], 7.0, 0.0, "dlascl2_ zero m x[0]");
        ASSERT_EQ_DBL(x[1], 8.0, 0.0, "dlascl2_ zero m x[1]");
        ASSERT_EQ_DBL(x[2], 9.0, 0.0, "dlascl2_ zero m x[2]");
        ASSERT_EQ_DBL(x[3], 10.0, 0.0, "dlascl2_ zero m x[3]");
    }
}

int main(void) {
    srand(42);
    test_dlascl2_basic();
    print_test_summary("dlascl2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
