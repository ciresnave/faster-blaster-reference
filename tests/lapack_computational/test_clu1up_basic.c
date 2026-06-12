/* Deterministic tests for clu1up_. */
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cf(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_clu1up_basic(void) {
    TEST_SUITE("clu1up_ basic");

    TEST_CASE("Rejects out-of-range update index");
    {
        int m = 1;
        int n = 1;
        int ldu = 1;
        int k = 1;
        int info = 0;
        float _Complex lu[1] = {make_cf(2.0F, 0.0F)};
        float _Complex y[1] = {make_cf(4.0F, 2.0F)};

        clu1up_(&m, &n, lu, &ldu, y, &k, &info);
        ASSERT_EQ_INT(info, -1, "clu1up_ rejects k outside matrix width");
    }

    TEST_CASE("Rejects missing LU storage");
    {
        int m = 1;
        int n = 1;
        int ldu = 1;
        int k = 0;
        int info = 0;
        float _Complex y[1] = {make_cf(4.0F, 2.0F)};

        clu1up_(&m, &n, NULL, &ldu, y, &k, &info);
        ASSERT_EQ_INT(info, -1, "clu1up_ rejects null LU storage");
    }

    TEST_CASE("Single-entry update applies complex correction");
    {
        int m = 1;
        int n = 1;
        int ldu = 1;
        int k = 0;
        int info = -1;
        float _Complex lu[1] = {make_cf(2.0F, 0.0F)};
        float _Complex y[1] = {make_cf(4.0F, 2.0F)};

        clu1up_(&m, &n, lu, &ldu, y, &k, &info);
        ASSERT_EQ_INT(info, 0, "clu1up_ accepts 1x1 update");
        ASSERT_EQ_FLT(crealf(lu[0]), 4.0F, 1.0E-6F, "clu1up_ updates the real part");
        ASSERT_EQ_FLT(cimagf(lu[0]), 1.0F, 1.0E-6F, "clu1up_ updates the imaginary part");
    }
}

int main(void) {
    test_clu1up_basic();
    print_test_summary("clu1up_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
