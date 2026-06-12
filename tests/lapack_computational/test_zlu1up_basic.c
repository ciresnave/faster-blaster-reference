/* Deterministic tests for zlu1up_. */
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_cd(double real_part, double imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_zlu1up_basic(void) {
    TEST_SUITE("zlu1up_ basic");

    TEST_CASE("Rejects out-of-range update index");
    {
        int m = 1;
        int n = 1;
        int ldu = 1;
        int k = 1;
        int info = 0;
        double _Complex lu[1] = {make_cd(2.0, 0.0)};
        double _Complex y[1] = {make_cd(4.0, 2.0)};

        zlu1up_(&m, &n, lu, &ldu, y, &k, &info);
        ASSERT_EQ_INT(info, -1, "zlu1up_ rejects k outside matrix width");
    }

    TEST_CASE("Rejects missing LU storage");
    {
        int m = 1;
        int n = 1;
        int ldu = 1;
        int k = 0;
        int info = 0;
        double _Complex y[1] = {make_cd(4.0, 2.0)};

        zlu1up_(&m, &n, NULL, &ldu, y, &k, &info);
        ASSERT_EQ_INT(info, -1, "zlu1up_ rejects null LU storage");
    }

    TEST_CASE("Single-entry update applies complex correction");
    {
        int m = 1;
        int n = 1;
        int ldu = 1;
        int k = 0;
        int info = -1;
        double _Complex lu[1] = {make_cd(2.0, 0.0)};
        double _Complex y[1] = {make_cd(4.0, 2.0)};

        zlu1up_(&m, &n, lu, &ldu, y, &k, &info);
        ASSERT_EQ_INT(info, 0, "zlu1up_ accepts 1x1 update");
        ASSERT_EQ_DBL(creal(lu[0]), 4.0, 1.0E-12, "zlu1up_ updates the real part");
        ASSERT_EQ_DBL(cimag(lu[0]), 1.0, 1.0E-12, "zlu1up_ updates the imaginary part");
    }
}

int main(void) {
    test_zlu1up_basic();
    print_test_summary("zlu1up_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
