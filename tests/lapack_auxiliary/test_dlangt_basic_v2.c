/* Additional deterministic tests for dlangt_. */
#include "../test_common.h"
#include <math.h>

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern double dlangt_(char *norm, int *n, double *dl, double *d, double *du);

static void test_dlangt_detects_invalid_norm_returns_zero(void) {
    TEST_SUITE("dlangt_ v2");

    TEST_CASE("Detects an invalid norm selector for a signed active tridiagonal subset by returning zero");
    {
        char norm = 'Q';
        int n = 4;
        double dl[3] = {-7.0, -1.0, -6.0};
        double d[4] = {2.0, -3.0, 4.0, -5.0};
        double du[3] = {1.0, -8.0, 2.0};

        double value = dlangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_DBL(value, 0.0, 1.0e-12, "dlangt_ returns zero for an invalid norm selector");
        ASSERT_EQ_DBL(dl[0], -7.0, 1.0e-12, "dlangt_ preserves the invalid-norm subdiagonal input");
        ASSERT_EQ_DBL(d[1], -3.0, 1.0e-12, "dlangt_ preserves the invalid-norm diagonal input");
        ASSERT_EQ_DBL(du[2], 2.0, 1.0e-12, "dlangt_ preserves the invalid-norm superdiagonal input");
    }
}

static void test_dlangt_lowercase_frobenius_norm(void) {
    TEST_CASE("Lowercase Frobenius selector uses every active tridiagonal entry");
    {
        char norm = 'e';
        int n = 3;
        double dl[2] = {8.0, 1.0};
        double d[3] = {2.0, 3.0, 4.0};
        double du[2] = {5.0, 7.0};

        double value = dlangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_DBL(value, sqrt(168.0), 1.0e-12,
                      "dlangt_ accepts a lowercase Frobenius selector");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0e-12, "dlangt_ preserves the Frobenius diagonal input");
        ASSERT_EQ_DBL(du[1], 7.0, 1.0e-12, "dlangt_ preserves the Frobenius superdiagonal input");
    }
}

static void test_dlangt_boundary_superdiagonal_dominates_max_norm(void) {
    TEST_CASE("Boundary superdiagonal entry dominates the max norm in a non-unit padded layout");
    {
        char norm = 'M';
        int n = 4;
        double dl_storage[5] = {-9.0, 1.0, 2.0, 3.0, -8.0};
        double d_storage[6] = {-7.0, 4.0, 5.0, 6.0, 7.0, -6.0};
        double du_storage[5] = {-5.0, 8.0, 9.0, 12.0, -4.0};
        double *dl = &dl_storage[1];
        double *d = &d_storage[1];
        double *du = &du_storage[1];

        double value = dlangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_DBL(value, 12.0, 1.0e-12,
                      "dlangt_ includes the boundary superdiagonal entry in the non-unit max-norm layout");
        ASSERT_EQ_DBL(d_storage[0], -7.0, 1.0e-12, "dlangt_ preserves the padded prefix in the non-unit layout");
        ASSERT_EQ_DBL(du_storage[4], -4.0, 1.0e-12, "dlangt_ preserves the padded suffix in the non-unit layout");
    }
}

static void test_dlangt_signed_active_subset_one_norm(void) {
    TEST_CASE("One norm uses absolute values from a signed active tridiagonal subset");
    {
        char norm = 'o';
        int n = 4;
        double dl[3] = {-7.0, -1.0, -6.0};
        double d[4] = {2.0, -3.0, 4.0, -5.0};
        double du[3] = {1.0, -8.0, 2.0};

        double value = dlangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_DBL(value, 18.0, 1.0e-12,
                      "dlangt_ uses absolute values for the signed one norm");
        ASSERT_EQ_DBL(dl[2], -6.0, 1.0e-12, "dlangt_ preserves the signed one-norm subdiagonal input");
        ASSERT_EQ_DBL(d[3], -5.0, 1.0e-12, "dlangt_ preserves the signed diagonal input");
    }
}

static void test_dlangt_signed_active_subset_infinity_norm(void) {
    TEST_CASE("Infinity norm uses absolute values from a signed active tridiagonal subset");
    {
        char norm = 'I';
        int n = 4;
        double dl[3] = {-100.0, -1.0, -1.0};
        double d[4] = {0.0, 0.0, 0.0, 0.0};
        double du[3] = {1.0, 1.0, 100.0};

        double value = dlangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_DBL(value, 101.0, 1.0e-12,
                      "dlangt_ uses absolute values for the signed infinity norm");
        ASSERT_EQ_DBL(du[2], 100.0, 1.0e-12, "dlangt_ preserves the signed infinity-norm superdiagonal input");
        ASSERT_EQ_DBL(dl[0], -100.0, 1.0e-12, "dlangt_ preserves the signed infinity-norm subdiagonal input");
    }
}

int main(void) {
    test_dlangt_detects_invalid_norm_returns_zero();
    test_dlangt_lowercase_frobenius_norm();
    test_dlangt_boundary_superdiagonal_dominates_max_norm();
    test_dlangt_signed_active_subset_one_norm();
    test_dlangt_signed_active_subset_infinity_norm();
    print_test_summary("dlangt_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}