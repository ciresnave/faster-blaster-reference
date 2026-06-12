/* Additional deterministic tests for zlangt_. */
#include "../test_common.h"
#include <math.h>

#define ZC(re, im) __builtin_complex((double)(re), (double)(im))

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern double zlangt_(char *norm, int *n, double _Complex *dl, double _Complex *d, double _Complex *du);

static void test_zlangt_detects_invalid_norm_returns_zero(void) {
    TEST_SUITE("zlangt_ v2");

    TEST_CASE("Detects an invalid norm selector for a signed active tridiagonal subset by returning zero");
    {
        char norm = 'Q';
        int n = 4;
        double _Complex dl[3] = {ZC(-7.0, 0.0), ZC(-1.0, 0.0), ZC(-6.0, 0.0)};
        double _Complex d[4] = {ZC(2.0, 0.0), ZC(-3.0, 0.0), ZC(4.0, 0.0), ZC(-5.0, 0.0)};
        double _Complex du[3] = {ZC(1.0, 0.0), ZC(-8.0, 0.0), ZC(2.0, 0.0)};

        double value = zlangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_DBL(value, 0.0, 1.0e-12, "zlangt_ returns zero for an invalid norm selector");
        ASSERT_EQ_DBL(creal(dl[0]), -7.0, 1.0e-12, "zlangt_ preserves the invalid-norm subdiagonal input");
        ASSERT_EQ_DBL(creal(d[1]), -3.0, 1.0e-12, "zlangt_ preserves the invalid-norm diagonal input");
        ASSERT_EQ_DBL(creal(du[2]), 2.0, 1.0e-12, "zlangt_ preserves the invalid-norm superdiagonal input");
    }
}

static void test_zlangt_lowercase_frobenius_norm(void) {
    TEST_CASE("Lowercase Frobenius selector uses every active tridiagonal entry");
    {
        char norm = 'e';
        int n = 3;
        double _Complex dl[2] = {ZC(8.0, 0.0), ZC(1.0, 0.0)};
        double _Complex d[3] = {ZC(2.0, 0.0), ZC(3.0, 4.0), ZC(4.0, 0.0)};
        double _Complex du[2] = {ZC(5.0, 0.0), ZC(0.0, 7.0)};

        double value = zlangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_DBL(value, sqrt(184.0), 1.0e-12,
                      "zlangt_ accepts a lowercase Frobenius selector");
        ASSERT_EQ_DBL(cimag(d[1]), 4.0, 1.0e-12, "zlangt_ preserves the Frobenius diagonal input");
        ASSERT_EQ_DBL(cimag(du[1]), 7.0, 1.0e-12, "zlangt_ preserves the Frobenius superdiagonal input");
    }
}

static void test_zlangt_boundary_superdiagonal_dominates_max_norm(void) {
    TEST_CASE("Boundary superdiagonal entry dominates the max norm in a non-unit padded layout");
    {
        char norm = 'M';
        int n = 4;
        double _Complex dl_storage[5] = {ZC(-9.0, 0.0), ZC(1.0, 0.0), ZC(2.0, 0.0), ZC(3.0, 0.0), ZC(-8.0, 0.0)};
        double _Complex d_storage[6] = {ZC(-7.0, 0.0), ZC(4.0, 0.0), ZC(5.0, 0.0), ZC(6.0, 0.0), ZC(7.0, 0.0), ZC(-6.0, 0.0)};
        double _Complex du_storage[5] = {ZC(-5.0, 0.0), ZC(8.0, 0.0), ZC(9.0, 0.0), ZC(12.0, 0.0), ZC(-4.0, 0.0)};
        double _Complex *dl = &dl_storage[1];
        double _Complex *d = &d_storage[1];
        double _Complex *du = &du_storage[1];

        double value = zlangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_DBL(value, 12.0, 1.0e-12,
                      "zlangt_ includes the boundary superdiagonal entry in the non-unit max-norm layout");
        ASSERT_EQ_DBL(creal(d_storage[0]), -7.0, 1.0e-12,
                      "zlangt_ preserves the padded prefix in the non-unit layout");
        ASSERT_EQ_DBL(creal(du_storage[4]), -4.0, 1.0e-12,
                      "zlangt_ preserves the padded suffix in the non-unit layout");
    }
}

static void test_zlangt_signed_active_subset_one_norm(void) {
    TEST_CASE("One norm uses absolute values from a signed active tridiagonal subset");
    {
        char norm = 'o';
        int n = 4;
        double _Complex dl[3] = {ZC(-7.0, 0.0), ZC(-1.0, 0.0), ZC(-6.0, 0.0)};
        double _Complex d[4] = {ZC(2.0, 0.0), ZC(-3.0, 0.0), ZC(4.0, 0.0), ZC(-5.0, 0.0)};
        double _Complex du[3] = {ZC(1.0, 0.0), ZC(-8.0, 0.0), ZC(2.0, 0.0)};

        double value = zlangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_DBL(value, 18.0, 1.0e-12,
                      "zlangt_ uses absolute values for the signed one norm");
        ASSERT_EQ_DBL(creal(dl[2]), -6.0, 1.0e-12, "zlangt_ preserves the signed one-norm subdiagonal input");
        ASSERT_EQ_DBL(creal(d[3]), -5.0, 1.0e-12, "zlangt_ preserves the signed diagonal input");
    }
}

static void test_zlangt_signed_active_subset_infinity_norm(void) {
    TEST_CASE("Infinity norm uses absolute values from a signed active tridiagonal subset");
    {
        char norm = 'I';
        int n = 4;
        double _Complex dl[3] = {ZC(-100.0, 0.0), ZC(-1.0, 0.0), ZC(-1.0, 0.0)};
        double _Complex d[4] = {ZC(0.0, 0.0), ZC(0.0, 0.0), ZC(0.0, 0.0), ZC(0.0, 0.0)};
        double _Complex du[3] = {ZC(1.0, 0.0), ZC(1.0, 0.0), ZC(100.0, 0.0)};

        double value = zlangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_DBL(value, 101.0, 1.0e-12,
                      "zlangt_ uses absolute values for the signed infinity norm");
        ASSERT_EQ_DBL(creal(du[2]), 100.0, 1.0e-12,
                  "zlangt_ preserves the signed infinity-norm superdiagonal input");
        ASSERT_EQ_DBL(creal(dl[0]), -100.0, 1.0e-12,
                      "zlangt_ preserves the signed infinity-norm subdiagonal input");
    }
}

int main(void) {
    test_zlangt_detects_invalid_norm_returns_zero();
    test_zlangt_lowercase_frobenius_norm();
    test_zlangt_boundary_superdiagonal_dominates_max_norm();
    test_zlangt_signed_active_subset_one_norm();
    test_zlangt_signed_active_subset_infinity_norm();
    print_test_summary("zlangt_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}