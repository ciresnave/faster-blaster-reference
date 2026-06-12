/* Additional deterministic tests for slangt_. */
#include "../test_common.h"
#include <math.h>

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern float slangt_(char *norm, int *n, float *dl, float *d, float *du);

static void test_slangt_detects_invalid_norm_returns_zero(void) {
    TEST_SUITE("slangt_ v2");

    TEST_CASE("Detects an invalid norm selector for a signed active tridiagonal subset by returning zero");
    {
        char norm = 'Q';
        int n = 4;
        float dl[3] = {-7.0F, -1.0F, -6.0F};
        float d[4] = {2.0F, -3.0F, 4.0F, -5.0F};
        float du[3] = {1.0F, -8.0F, 2.0F};

        float value = slangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_FLT(value, 0.0F, 1.0e-5F, "slangt_ returns zero for an invalid norm selector");
        ASSERT_EQ_FLT(dl[0], -7.0F, 1.0e-5F, "slangt_ preserves the invalid-norm subdiagonal input");
        ASSERT_EQ_FLT(d[1], -3.0F, 1.0e-5F, "slangt_ preserves the invalid-norm diagonal input");
        ASSERT_EQ_FLT(du[2], 2.0F, 1.0e-5F, "slangt_ preserves the invalid-norm superdiagonal input");
    }
}

static void test_slangt_lowercase_frobenius_norm(void) {
    TEST_CASE("Lowercase Frobenius selector uses every active tridiagonal entry");
    {
        char norm = 'e';
        int n = 3;
        float dl[2] = {8.0F, 1.0F};
        float d[3] = {2.0F, 3.0F, 4.0F};
        float du[2] = {5.0F, 7.0F};

        float value = slangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_FLT(value, sqrtf(168.0F), 1.0e-5F,
                      "slangt_ accepts a lowercase Frobenius selector");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0e-5F, "slangt_ preserves the Frobenius diagonal input");
        ASSERT_EQ_FLT(du[1], 7.0F, 1.0e-5F, "slangt_ preserves the Frobenius superdiagonal input");
    }
}

static void test_slangt_boundary_superdiagonal_dominates_max_norm(void) {
    TEST_CASE("Boundary superdiagonal entry dominates the max norm in a non-unit padded layout");
    {
        char norm = 'M';
        int n = 4;
        float dl_storage[5] = {-9.0F, 1.0F, 2.0F, 3.0F, -8.0F};
        float d_storage[6] = {-7.0F, 4.0F, 5.0F, 6.0F, 7.0F, -6.0F};
        float du_storage[5] = {-5.0F, 8.0F, 9.0F, 12.0F, -4.0F};
        float *dl = &dl_storage[1];
        float *d = &d_storage[1];
        float *du = &du_storage[1];

        float value = slangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_FLT(value, 12.0F, 1.0e-5F,
                      "slangt_ includes the boundary superdiagonal entry in the non-unit max-norm layout");
        ASSERT_EQ_FLT(d_storage[0], -7.0F, 1.0e-5F, "slangt_ preserves the padded prefix in the non-unit layout");
        ASSERT_EQ_FLT(du_storage[4], -4.0F, 1.0e-5F, "slangt_ preserves the padded suffix in the non-unit layout");
    }
}

static void test_slangt_signed_active_subset_one_norm(void) {
    TEST_CASE("One norm uses absolute values from a signed active tridiagonal subset");
    {
        char norm = 'o';
        int n = 4;
        float dl[3] = {-7.0F, -1.0F, -6.0F};
        float d[4] = {2.0F, -3.0F, 4.0F, -5.0F};
        float du[3] = {1.0F, -8.0F, 2.0F};

        float value = slangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_FLT(value, 18.0F, 1.0e-5F,
                      "slangt_ uses absolute values for the signed one norm");
        ASSERT_EQ_FLT(dl[2], -6.0F, 1.0e-5F, "slangt_ preserves the signed one-norm subdiagonal input");
        ASSERT_EQ_FLT(d[3], -5.0F, 1.0e-5F, "slangt_ preserves the signed diagonal input");
    }
}

static void test_slangt_signed_active_subset_infinity_norm(void) {
    TEST_CASE("Infinity norm uses absolute values from a signed active tridiagonal subset");
    {
        char norm = 'I';
        int n = 4;
        float dl[3] = {-100.0F, -1.0F, -1.0F};
        float d[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float du[3] = {1.0F, 1.0F, 100.0F};

        float value = slangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_FLT(value, 101.0F, 1.0e-5F,
                      "slangt_ uses absolute values for the signed infinity norm");
        ASSERT_EQ_FLT(du[2], 100.0F, 1.0e-5F, "slangt_ preserves the signed infinity-norm superdiagonal input");
        ASSERT_EQ_FLT(dl[0], -100.0F, 1.0e-5F, "slangt_ preserves the signed infinity-norm subdiagonal input");
    }
}

int main(void) {
    test_slangt_detects_invalid_norm_returns_zero();
    test_slangt_lowercase_frobenius_norm();
    test_slangt_boundary_superdiagonal_dominates_max_norm();
    test_slangt_signed_active_subset_one_norm();
    test_slangt_signed_active_subset_infinity_norm();
    print_test_summary("slangt_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}