/* Deterministic tests for clascl2_. */
#include "../test_common.h"
#include <blas_reference.h>

static void assert_complexf_eq(float _Complex actual, float expected_real, float expected_imag, float tol,
                               const char *label) {
    ASSERT_EQ_FLT(__real__ actual, expected_real, tol, label);
    ASSERT_EQ_FLT(__imag__ actual, expected_imag, tol, label);
}

static void test_clascl2_basic(void) {
    TEST_SUITE("clascl2_ basic");

    TEST_CASE("scales each complex column and leaves padding rows untouched");
    {
        int m = 2;
        int n = 3;
        int ldx = 3;
        float d[3] = {2.0F, -1.0F, 0.5F};
        float _Complex x[9] = {csetf(1.0F, 1.0F), csetf(2.0F, 2.0F), csetf(90.0F, 90.0F),
                               csetf(3.0F, 3.0F), csetf(4.0F, 4.0F), csetf(80.0F, 80.0F),
                               csetf(5.0F, 5.0F), csetf(6.0F, 6.0F), csetf(70.0F, 70.0F)};

        clascl2_(&m, &n, d, x, &ldx);

        assert_complexf_eq(x[0], 2.0F, 2.0F, 1.0e-6F, "clascl2_ col 0 row 0");
        assert_complexf_eq(x[1], 4.0F, 4.0F, 1.0e-6F, "clascl2_ col 0 row 1");
        assert_complexf_eq(x[2], 90.0F, 90.0F, 0.0F, "clascl2_ col 0 padding");
        assert_complexf_eq(x[3], -3.0F, -3.0F, 1.0e-6F, "clascl2_ col 1 row 0");
        assert_complexf_eq(x[4], -4.0F, -4.0F, 1.0e-6F, "clascl2_ col 1 row 1");
        assert_complexf_eq(x[5], 80.0F, 80.0F, 0.0F, "clascl2_ col 1 padding");
        assert_complexf_eq(x[6], 2.5F, 2.5F, 1.0e-6F, "clascl2_ col 2 row 0");
        assert_complexf_eq(x[7], 3.0F, 3.0F, 1.0e-6F, "clascl2_ col 2 row 1");
        assert_complexf_eq(x[8], 70.0F, 70.0F, 0.0F, "clascl2_ col 2 padding");
    }

    TEST_CASE("zero dimensions leave the matrix unchanged");
    {
        int m = 0;
        int n = 2;
        int ldx = 2;
        float d[2] = {3.0F, 4.0F};
        float _Complex x[4] = {csetf(7.0F, 1.0F), csetf(8.0F, 2.0F), csetf(9.0F, 3.0F), csetf(10.0F, 4.0F)};

        clascl2_(&m, &n, d, x, &ldx);

        assert_complexf_eq(x[0], 7.0F, 1.0F, 0.0F, "clascl2_ zero m x[0]");
        assert_complexf_eq(x[1], 8.0F, 2.0F, 0.0F, "clascl2_ zero m x[1]");
        assert_complexf_eq(x[2], 9.0F, 3.0F, 0.0F, "clascl2_ zero m x[2]");
        assert_complexf_eq(x[3], 10.0F, 4.0F, 0.0F, "clascl2_ zero m x[3]");
    }
}

int main(void) {
    srand(42);
    test_clascl2_basic();
    print_test_summary("clascl2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
