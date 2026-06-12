/* Additional deterministic tests for clangb_. */
#include "../test_common.h"
#include <math.h>

#define FC(re, im) __builtin_complex((float)(re), (float)(im))

extern float clangb_(char *norm, int *n, int *kl, int *ku, float _Complex *ab, int *ldab, float *rwork);

static void test_clangb_active_subset_one_norm_nonunit_padded_band_layout(void) {
    TEST_SUITE("clangb_ v2");

    TEST_CASE("Active subset in a non-unit padded band layout uses only active entries for the one norm");
    {
        char norm = '1';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        float _Complex ab[15] = {FC(81.0F, 0.0F), FC(3.0F, 4.0F), FC(-1.0F, 0.0F), FC(82.0F, 0.0F), FC(83.0F, 0.0F),
                                 FC(0.0F, 2.0F), FC(6.0F, 8.0F), FC(4.0F, 0.0F), FC(84.0F, 0.0F), FC(85.0F, 0.0F),
                                 FC(0.0F, 5.0F), FC(8.0F, 15.0F), FC(86.0F, 0.0F), FC(87.0F, 0.0F), FC(88.0F, 0.0F)};
        float rwork[5] = {91.0F, 92.0F, 93.0F, 94.0F, 95.0F};

        float value = clangb_(&norm, &n, &kl, &ku, ab, &ldab, rwork);

        ASSERT_EQ_FLT(value, 22.0F, 1.0e-5F,
                      "clangb_ computes the active subset one norm in a non-unit padded band layout");
        ASSERT_EQ_FLT(crealf(ab[0]), 81.0F, 1.0e-5F,
                      "clangb_ preserves the leading padded complex band sentinel");
        ASSERT_EQ_FLT(crealf(ab[14]), 88.0F, 1.0e-5F,
                      "clangb_ preserves the trailing padded complex band sentinel");
    }
}

static void test_clangb_active_subset_infinity_norm_nonunit_padded_band_layout(void) {
    TEST_CASE("Active subset in a non-unit padded band layout uses only active entries for the infinity norm");
    {
        char norm = 'i';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        float _Complex ab[15] = {FC(101.0F, 0.0F), FC(3.0F, 4.0F), FC(-1.0F, 0.0F), FC(102.0F, 0.0F), FC(103.0F, 0.0F),
                                 FC(0.0F, 2.0F), FC(6.0F, 8.0F), FC(4.0F, 0.0F), FC(104.0F, 0.0F), FC(105.0F, 0.0F),
                                 FC(0.0F, 5.0F), FC(8.0F, 15.0F), FC(106.0F, 0.0F), FC(107.0F, 0.0F), FC(108.0F, 0.0F)};
        float rwork[5] = {111.0F, 112.0F, 113.0F, 114.0F, 115.0F};

        float value = clangb_(&norm, &n, &kl, &ku, ab, &ldab, rwork);

        ASSERT_EQ_FLT(value, 21.0F, 1.0e-5F,
                      "clangb_ computes the active subset infinity norm in a non-unit padded band layout");
        ASSERT_EQ_FLT(crealf(ab[3]), 102.0F, 1.0e-5F,
                      "clangb_ preserves the upper padded complex band sentinel");
        ASSERT_EQ_FLT(rwork[4], 115.0F, 1.0e-5F,
                      "clangb_ preserves the trailing complex work padding");
    }
}

static void test_clangb_detects_invalid_norm_nonunit_padded_band_layout(void) {
    TEST_CASE("Detects an invalid norm selector in a non-unit padded band layout by returning zero");
    {
        char norm = 'Q';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        float _Complex ab[15] = {FC(121.0F, 0.0F), FC(3.0F, 4.0F), FC(-1.0F, 0.0F), FC(122.0F, 0.0F), FC(123.0F, 0.0F),
                                 FC(0.0F, 2.0F), FC(6.0F, 8.0F), FC(4.0F, 0.0F), FC(124.0F, 0.0F), FC(125.0F, 0.0F),
                                 FC(0.0F, 5.0F), FC(8.0F, 15.0F), FC(126.0F, 0.0F), FC(127.0F, 0.0F), FC(128.0F, 0.0F)};
        float rwork[5] = {131.0F, 132.0F, 133.0F, 134.0F, 135.0F};

        float value = clangb_(&norm, &n, &kl, &ku, ab, &ldab, rwork);

        ASSERT_EQ_FLT(value, 0.0F, 1.0e-5F,
                      "clangb_ returns zero for an invalid norm selector");
        ASSERT_EQ_FLT(crealf(ab[8]), 124.0F, 1.0e-5F,
                      "clangb_ preserves invalid-norm padded complex band storage");
        ASSERT_EQ_FLT(rwork[0], 131.0F, 1.0e-5F,
                      "clangb_ preserves the invalid-norm complex work buffer start");
    }
}

static void test_clangb_boundary_singleton_nonunit_padded_band_layout(void) {
    TEST_CASE("Boundary singleton in a non-unit padded band layout honors a lowercase selector and ignores trailing band padding");
    {
        char norm = 'm';
        int n = 1;
        int kl = 0;
        int ku = 0;
        int ldab = 3;
        float _Complex ab_storage[5] = {FC(141.0F, 0.0F), FC(3.0F, 4.0F), FC(142.0F, 0.0F), FC(143.0F, 0.0F),
                                        FC(144.0F, 0.0F)};
        float _Complex *ab = ab_storage + 1;
        float rwork[3] = {151.0F, 152.0F, 153.0F};

        float value = clangb_(&norm, &n, &kl, &ku, ab, &ldab, rwork);

        ASSERT_EQ_FLT(value, 5.0F, 1.0e-5F,
                      "clangb_ uses only the singleton active entry in the non-unit padded band layout");
        ASSERT_EQ_FLT(crealf(ab_storage[0]), 141.0F, 1.0e-5F,
                      "clangb_ preserves the singleton leading complex sentinel");
        ASSERT_EQ_FLT(crealf(ab_storage[3]), 143.0F, 1.0e-5F,
                      "clangb_ preserves the singleton trailing band padding");
    }
}

static void test_clangb_active_subset_frobenius_norm_nonunit_padded_band_layout(void) {
    TEST_CASE("Active subset in a non-unit padded band layout uses only active entries for the Frobenius norm");
    {
        char norm = 'F';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        float _Complex ab[15] = {FC(161.0F, 0.0F), FC(3.0F, 4.0F), FC(-1.0F, 0.0F), FC(162.0F, 0.0F), FC(163.0F, 0.0F),
                                 FC(0.0F, 2.0F), FC(6.0F, 8.0F), FC(4.0F, 0.0F), FC(164.0F, 0.0F), FC(165.0F, 0.0F),
                                 FC(0.0F, 5.0F), FC(8.0F, 15.0F), FC(166.0F, 0.0F), FC(167.0F, 0.0F), FC(168.0F, 0.0F)};
        float rwork[5] = {171.0F, 172.0F, 173.0F, 174.0F, 175.0F};

        float value = clangb_(&norm, &n, &kl, &ku, ab, &ldab, rwork);

        ASSERT_EQ_FLT(value, sqrtf(460.0F), 1.0e-5F,
                      "clangb_ computes the active subset Frobenius norm in a non-unit padded band layout");
        ASSERT_EQ_FLT(crealf(ab[9]), 165.0F, 1.0e-5F,
                      "clangb_ preserves Frobenius padded complex storage beyond the active subset");
        ASSERT_EQ_FLT(rwork[4], 175.0F, 1.0e-5F,
                      "clangb_ preserves the Frobenius complex work buffer tail");
    }
}

static void test_clangb_active_subset_max_norm_nonunit_padded_band_layout(void) {
    TEST_CASE("Active subset in a non-unit padded band layout uses only active entries for the max norm");
    {
        char norm = 'M';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        float _Complex ab[15] = {FC(181.0F, 0.0F), FC(3.0F, 4.0F), FC(-1.0F, 0.0F), FC(182.0F, 0.0F), FC(183.0F, 0.0F),
                                 FC(0.0F, 2.0F), FC(6.0F, 8.0F), FC(4.0F, 0.0F), FC(184.0F, 0.0F), FC(185.0F, 0.0F),
                                 FC(0.0F, 5.0F), FC(8.0F, 15.0F), FC(186.0F, 0.0F), FC(187.0F, 0.0F), FC(188.0F, 0.0F)};
        float rwork[5] = {191.0F, 192.0F, 193.0F, 194.0F, 195.0F};

        float value = clangb_(&norm, &n, &kl, &ku, ab, &ldab, rwork);

        ASSERT_EQ_FLT(value, 17.0F, 1.0e-5F,
                      "clangb_ computes the active subset max norm in a non-unit padded band layout");
        ASSERT_EQ_FLT(crealf(ab[4]), 183.0F, 1.0e-5F,
                      "clangb_ preserves max-norm padded complex storage above the active subset");
        ASSERT_EQ_FLT(rwork[2], 193.0F, 1.0e-5F,
                      "clangb_ preserves the max-norm complex work buffer interior padding");
    }
}

int main(void) {
    test_clangb_active_subset_one_norm_nonunit_padded_band_layout();
    test_clangb_active_subset_infinity_norm_nonunit_padded_band_layout();
    test_clangb_detects_invalid_norm_nonunit_padded_band_layout();
    test_clangb_boundary_singleton_nonunit_padded_band_layout();
    test_clangb_active_subset_frobenius_norm_nonunit_padded_band_layout();
    test_clangb_active_subset_max_norm_nonunit_padded_band_layout();
    print_test_summary("clangb_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}