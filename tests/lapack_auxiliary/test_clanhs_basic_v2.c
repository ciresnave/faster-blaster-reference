/* Additional deterministic tests for clanhs_. */
#include "../test_common.h"
#include <math.h>

#define FC(re, im) __builtin_complex((float)(re), (float)(im))

extern float clanhs_(char *norm, int *n, float _Complex *a, int *lda, float *work);

static void test_clanhs_upper_hessenberg_subset_one_norm(void) {
    TEST_SUITE("clanhs_ v2");

    TEST_CASE("Upper Hessenberg active subset in non-unit leading dimension layout uses only active entries for the "
              "one norm");
    {
        char norm = 'O';
        int n = 4;
        int lda = 6;
        float _Complex a[24] = {
            FC(1.0F, 0.0F),  FC(2.0F, 0.0F),  FC(900.0F, 0.0F), FC(901.0F, 0.0F), FC(902.0F, 0.0F), FC(903.0F, 0.0F),
            FC(3.0F, 0.0F),  FC(4.0F, 0.0F),  FC(5.0F, 0.0F),   FC(904.0F, 0.0F), FC(905.0F, 0.0F), FC(906.0F, 0.0F),
            FC(6.0F, 0.0F),  FC(7.0F, 0.0F),  FC(8.0F, 0.0F),   FC(9.0F, 0.0F),   FC(907.0F, 0.0F), FC(908.0F, 0.0F),
            FC(10.0F, 0.0F), FC(11.0F, 0.0F), FC(12.0F, 0.0F),  FC(13.0F, 0.0F),  FC(909.0F, 0.0F), FC(910.0F, 0.0F)};
        float work[6] = {101.0F, 102.0F, 103.0F, 104.0F, 105.0F, 106.0F};

        float value = clanhs_(&norm, &n, a, &lda, work);

        ASSERT_EQ_FLT(value, 46.0F, 1.0e-5F, "clanhs_ computes the one norm from only the active Hessenberg subset");
        ASSERT_EQ_FLT(work[0], 101.0F, 1.0e-5F,
                      "clanhs_ preserves the work buffer for a non-infinity norm at the start");
        ASSERT_EQ_FLT(work[5], 106.0F, 1.0e-5F, "clanhs_ preserves the work buffer for a non-infinity norm at the end");
    }
}

static void test_clanhs_upper_hessenberg_subset_infinity_norm(void) {
    TEST_CASE("Upper Hessenberg active subset in non-unit leading dimension layout uses only active entries for the "
              "infinity norm");
    {
        char norm = 'i';
        int n = 4;
        int lda = 6;
        float _Complex a[24] = {
            FC(1.0F, 0.0F),  FC(2.0F, 0.0F),  FC(900.0F, 0.0F), FC(901.0F, 0.0F), FC(902.0F, 0.0F), FC(903.0F, 0.0F),
            FC(3.0F, 0.0F),  FC(4.0F, 0.0F),  FC(5.0F, 0.0F),   FC(904.0F, 0.0F), FC(905.0F, 0.0F), FC(906.0F, 0.0F),
            FC(6.0F, 0.0F),  FC(7.0F, 0.0F),  FC(8.0F, 0.0F),   FC(9.0F, 0.0F),   FC(907.0F, 0.0F), FC(908.0F, 0.0F),
            FC(10.0F, 0.0F), FC(11.0F, 0.0F), FC(12.0F, 0.0F),  FC(13.0F, 0.0F),  FC(909.0F, 0.0F), FC(910.0F, 0.0F)};
        float work[6] = {201.0F, 202.0F, 203.0F, 204.0F, 205.0F, 206.0F};

        float value = clanhs_(&norm, &n, a, &lda, work);

        ASSERT_EQ_FLT(value, 25.0F, 1.0e-5F, "clanhs_ computes the infinity norm from the active Hessenberg subset");
        ASSERT_EQ_FLT(work[0], 20.0F, 1.0e-5F,
                      "clanhs_ resets and accumulates the first row sum for the infinity norm");
        ASSERT_EQ_FLT(work[3], 22.0F, 1.0e-5F, "clanhs_ accumulates the final active row sum for the infinity norm");
        ASSERT_EQ_FLT(work[5], 206.0F, 1.0e-5F, "clanhs_ leaves padding beyond n unchanged in the work buffer");
    }
}

static void test_clanhs_detects_invalid_norm_frobenius_fallback(void) {
    TEST_CASE(
        "Detects an invalid norm selector in non-unit leading dimension layout by falling back to the Frobenius norm");
    {
        char norm = 'Q';
        int n = 4;
        int lda = 6;
        float _Complex a[24] = {
            FC(1.0F, 0.0F),  FC(2.0F, 0.0F),  FC(900.0F, 0.0F), FC(901.0F, 0.0F), FC(902.0F, 0.0F), FC(903.0F, 0.0F),
            FC(3.0F, 0.0F),  FC(4.0F, 0.0F),  FC(5.0F, 0.0F),   FC(904.0F, 0.0F), FC(905.0F, 0.0F), FC(906.0F, 0.0F),
            FC(6.0F, 0.0F),  FC(7.0F, 0.0F),  FC(8.0F, 0.0F),   FC(9.0F, 0.0F),   FC(907.0F, 0.0F), FC(908.0F, 0.0F),
            FC(10.0F, 0.0F), FC(11.0F, 0.0F), FC(12.0F, 0.0F),  FC(13.0F, 0.0F),  FC(909.0F, 0.0F), FC(910.0F, 0.0F)};
        float work[6] = {301.0F, 302.0F, 303.0F, 304.0F, 305.0F, 306.0F};

        float value = clanhs_(&norm, &n, a, &lda, work);

        ASSERT_EQ_FLT(value, sqrtf(819.0F), 1.0e-5F,
                      "clanhs_ uses the Frobenius fallback for an invalid norm selector");
        ASSERT_EQ_FLT(work[0], 301.0F, 1.0e-5F,
                      "clanhs_ preserves the work buffer after an invalid non-infinity norm at the start");
        ASSERT_EQ_FLT(work[5], 306.0F, 1.0e-5F,
                      "clanhs_ preserves the work buffer after an invalid non-infinity norm at the end");
    }
}

static void test_clanhs_lowercase_max_selector_stride_layout(void) {
    TEST_CASE("Lowercase max selector in non-unit leading dimension layout ignores below-subdiagonal sentinels");
    {
        char norm = 'm';
        int n = 4;
        int lda = 6;
        float _Complex a[24] = {
            FC(1.0F, 0.0F),  FC(2.0F, 0.0F),  FC(900.0F, 0.0F), FC(901.0F, 0.0F), FC(902.0F, 0.0F), FC(903.0F, 0.0F),
            FC(3.0F, 0.0F),  FC(4.0F, 0.0F),  FC(5.0F, 0.0F),   FC(904.0F, 0.0F), FC(905.0F, 0.0F), FC(906.0F, 0.0F),
            FC(6.0F, 0.0F),  FC(7.0F, 0.0F),  FC(8.0F, 0.0F),   FC(9.0F, 0.0F),   FC(907.0F, 0.0F), FC(908.0F, 0.0F),
            FC(10.0F, 0.0F), FC(11.0F, 0.0F), FC(12.0F, 0.0F),  FC(13.0F, 0.0F),  FC(909.0F, 0.0F), FC(910.0F, 0.0F)};
        float work[6] = {401.0F, 402.0F, 403.0F, 404.0F, 405.0F, 406.0F};

        float value = clanhs_(&norm, &n, a, &lda, work);

        ASSERT_EQ_FLT(value, 13.0F, 1.0e-5F, "clanhs_ ignores below-subdiagonal sentinels for the max norm");
        ASSERT_EQ_FLT(work[0], 401.0F, 1.0e-5F, "clanhs_ preserves the lowercase max-norm work buffer at the start");
        ASSERT_EQ_FLT(work[5], 406.0F, 1.0e-5F, "clanhs_ preserves the lowercase max-norm work buffer at the end");
    }
}

static void test_clanhs_signed_active_subset_one_norm(void) {
    TEST_CASE(
        "One norm in non-unit leading dimension layout uses absolute values from a signed active Hessenberg subset");
    {
        char norm = 'o';
        int n = 3;
        int lda = 5;
        float _Complex a[15] = {FC(-2.0F, 0.0F), FC(5.0F, 0.0F),  FC(700.0F, 0.0F), FC(701.0F, 0.0F), FC(702.0F, 0.0F),
                                FC(3.0F, 0.0F),  FC(-6.0F, 0.0F), FC(8.0F, 0.0F),   FC(703.0F, 0.0F), FC(704.0F, 0.0F),
                                FC(-4.0F, 0.0F), FC(7.0F, 0.0F),  FC(-9.0F, 0.0F),  FC(705.0F, 0.0F), FC(706.0F, 0.0F)};
        float work[5] = {501.0F, 502.0F, 503.0F, 504.0F, 505.0F};

        float value = clanhs_(&norm, &n, a, &lda, work);

        ASSERT_EQ_FLT(value, 20.0F, 1.0e-5F, "clanhs_ uses absolute values from the signed active Hessenberg subset");
        ASSERT_EQ_FLT(work[0], 501.0F, 1.0e-5F, "clanhs_ preserves the signed-subset work buffer at the start");
        ASSERT_EQ_FLT(work[4], 505.0F, 1.0e-5F, "clanhs_ preserves the signed-subset work buffer at the end");
    }
}

int main(void) {
    test_clanhs_upper_hessenberg_subset_one_norm();
    test_clanhs_upper_hessenberg_subset_infinity_norm();
    test_clanhs_detects_invalid_norm_frobenius_fallback();
    test_clanhs_lowercase_max_selector_stride_layout();
    test_clanhs_signed_active_subset_one_norm();
    print_test_summary("clanhs_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}