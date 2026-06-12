/* Additional deterministic tests for clangt_. */
#include "../test_common.h"
#include <math.h>

#define FC(re, im) __builtin_complex((float)(re), (float)(im))

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern float clangt_(char *norm, int *n, float _Complex *dl, float _Complex *d, float _Complex *du);

static void test_clangt_detects_invalid_norm_returns_zero(void) {
    TEST_SUITE("clangt_ v2");

    TEST_CASE("Detects an invalid norm selector for a signed active tridiagonal subset by returning zero");
    {
        char norm = 'Q';
        int n = 4;
        float _Complex dl[3] = {FC(-7.0F, 0.0F), FC(-1.0F, 0.0F), FC(-6.0F, 0.0F)};
        float _Complex d[4] = {FC(2.0F, 0.0F), FC(-3.0F, 0.0F), FC(4.0F, 0.0F), FC(-5.0F, 0.0F)};
        float _Complex du[3] = {FC(1.0F, 0.0F), FC(-8.0F, 0.0F), FC(2.0F, 0.0F)};

        float value = clangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_FLT(value, 0.0F, 1.0e-5F, "clangt_ returns zero for an invalid norm selector");
        ASSERT_EQ_FLT(crealf(dl[0]), -7.0F, 1.0e-5F, "clangt_ preserves the invalid-norm subdiagonal input");
        ASSERT_EQ_FLT(crealf(d[1]), -3.0F, 1.0e-5F, "clangt_ preserves the invalid-norm diagonal input");
        ASSERT_EQ_FLT(crealf(du[2]), 2.0F, 1.0e-5F, "clangt_ preserves the invalid-norm superdiagonal input");
    }
}

static void test_clangt_lowercase_frobenius_norm(void) {
    TEST_CASE("Lowercase Frobenius selector uses every active tridiagonal entry");
    {
        char norm = 'e';
        int n = 3;
        float _Complex dl[2] = {FC(8.0F, 0.0F), FC(1.0F, 0.0F)};
        float _Complex d[3] = {FC(2.0F, 0.0F), FC(3.0F, 4.0F), FC(4.0F, 0.0F)};
        float _Complex du[2] = {FC(5.0F, 0.0F), FC(0.0F, 7.0F)};

        float value = clangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_FLT(value, sqrtf(184.0F), 1.0e-5F,
                      "clangt_ accepts a lowercase Frobenius selector");
        ASSERT_EQ_FLT(cimagf(d[1]), 4.0F, 1.0e-5F, "clangt_ preserves the Frobenius diagonal input");
        ASSERT_EQ_FLT(cimagf(du[1]), 7.0F, 1.0e-5F, "clangt_ preserves the Frobenius superdiagonal input");
    }
}

static void test_clangt_boundary_superdiagonal_dominates_max_norm(void) {
    TEST_CASE("Boundary superdiagonal entry dominates the max norm in a non-unit padded layout");
    {
        char norm = 'M';
        int n = 4;
        float _Complex dl_storage[5] = {FC(-9.0F, 0.0F), FC(1.0F, 0.0F), FC(2.0F, 0.0F), FC(3.0F, 0.0F), FC(-8.0F, 0.0F)};
        float _Complex d_storage[6] = {FC(-7.0F, 0.0F), FC(4.0F, 0.0F), FC(5.0F, 0.0F), FC(6.0F, 0.0F), FC(7.0F, 0.0F), FC(-6.0F, 0.0F)};
        float _Complex du_storage[5] = {FC(-5.0F, 0.0F), FC(8.0F, 0.0F), FC(9.0F, 0.0F), FC(12.0F, 0.0F), FC(-4.0F, 0.0F)};
        float _Complex *dl = &dl_storage[1];
        float _Complex *d = &d_storage[1];
        float _Complex *du = &du_storage[1];

        float value = clangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_FLT(value, 12.0F, 1.0e-5F,
                      "clangt_ includes the boundary superdiagonal entry in the non-unit max-norm layout");
        ASSERT_EQ_FLT(crealf(d_storage[0]), -7.0F, 1.0e-5F,
                      "clangt_ preserves the padded prefix in the non-unit layout");
        ASSERT_EQ_FLT(crealf(du_storage[4]), -4.0F, 1.0e-5F,
                      "clangt_ preserves the padded suffix in the non-unit layout");
    }
}

static void test_clangt_signed_active_subset_one_norm(void) {
    TEST_CASE("One norm uses absolute values from a signed active tridiagonal subset");
    {
        char norm = 'o';
        int n = 4;
        float _Complex dl[3] = {FC(-7.0F, 0.0F), FC(-1.0F, 0.0F), FC(-6.0F, 0.0F)};
        float _Complex d[4] = {FC(2.0F, 0.0F), FC(-3.0F, 0.0F), FC(4.0F, 0.0F), FC(-5.0F, 0.0F)};
        float _Complex du[3] = {FC(1.0F, 0.0F), FC(-8.0F, 0.0F), FC(2.0F, 0.0F)};

        float value = clangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_FLT(value, 18.0F, 1.0e-5F,
                      "clangt_ uses absolute values for the signed one norm");
        ASSERT_EQ_FLT(crealf(dl[2]), -6.0F, 1.0e-5F, "clangt_ preserves the signed one-norm subdiagonal input");
        ASSERT_EQ_FLT(crealf(d[3]), -5.0F, 1.0e-5F, "clangt_ preserves the signed diagonal input");
    }
}

static void test_clangt_signed_active_subset_infinity_norm(void) {
    TEST_CASE("Infinity norm uses absolute values from a signed active tridiagonal subset");
    {
        char norm = 'I';
        int n = 4;
        float _Complex dl[3] = {FC(-100.0F, 0.0F), FC(-1.0F, 0.0F), FC(-1.0F, 0.0F)};
        float _Complex d[4] = {FC(0.0F, 0.0F), FC(0.0F, 0.0F), FC(0.0F, 0.0F), FC(0.0F, 0.0F)};
        float _Complex du[3] = {FC(1.0F, 0.0F), FC(1.0F, 0.0F), FC(100.0F, 0.0F)};

        float value = clangt_(&norm, &n, dl, d, du);

        ASSERT_EQ_FLT(value, 101.0F, 1.0e-5F,
                      "clangt_ uses absolute values for the signed infinity norm");
        ASSERT_EQ_FLT(crealf(du[2]), 100.0F, 1.0e-5F,
                  "clangt_ preserves the signed infinity-norm superdiagonal input");
        ASSERT_EQ_FLT(crealf(dl[0]), -100.0F, 1.0e-5F,
                      "clangt_ preserves the signed infinity-norm subdiagonal input");
    }
}

int main(void) {
    test_clangt_detects_invalid_norm_returns_zero();
    test_clangt_lowercase_frobenius_norm();
    test_clangt_boundary_superdiagonal_dominates_max_norm();
    test_clangt_signed_active_subset_one_norm();
    test_clangt_signed_active_subset_infinity_norm();
    print_test_summary("clangt_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}