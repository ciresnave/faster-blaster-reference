/* Additional deterministic tests for slangb_. */
#include "../test_common.h"
#include <math.h>

extern float slangb_(char *norm, int *n, int *kl, int *ku, float *ab, int *ldab, float *work);

static void test_slangb_active_subset_one_norm_nonunit_padded_band_layout(void) {
    TEST_SUITE("slangb_ v2");

    TEST_CASE("Active subset in a non-unit padded band layout uses only active entries for the one norm");
    {
        char norm = '1';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        float ab[15] = {81.0F, 2.0F, 3.0F, 82.0F, 83.0F, -1.0F, 4.0F, -6.0F, 84.0F, 85.0F,
                        5.0F, 7.0F, 86.0F, 87.0F, 88.0F};
        float work[5] = {91.0F, 92.0F, 93.0F, 94.0F, 95.0F};

        float value = slangb_(&norm, &n, &kl, &ku, ab, &ldab, work);

        ASSERT_EQ_FLT(value, 12.0F, 1.0e-5F,
                      "slangb_ computes the active subset one norm in a non-unit padded band layout");
        ASSERT_EQ_FLT(ab[0], 81.0F, 1.0e-5F,
                      "slangb_ preserves the leading padded band sentinel");
        ASSERT_EQ_FLT(ab[14], 88.0F, 1.0e-5F,
                      "slangb_ preserves the trailing padded band sentinel");
    }
}

static void test_slangb_active_subset_infinity_norm_nonunit_padded_band_layout(void) {
    TEST_CASE("Active subset in a non-unit padded band layout uses only active entries for the infinity norm");
    {
        char norm = 'i';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        float ab[15] = {101.0F, 2.0F, 3.0F, 102.0F, 103.0F, -1.0F, 4.0F, -6.0F, 104.0F, 105.0F,
                        5.0F, 7.0F, 106.0F, 107.0F, 108.0F};
        float work[5] = {111.0F, 112.0F, 113.0F, 114.0F, 115.0F};

        float value = slangb_(&norm, &n, &kl, &ku, ab, &ldab, work);

        ASSERT_EQ_FLT(value, 13.0F, 1.0e-5F,
                      "slangb_ computes the active subset infinity norm in a non-unit padded band layout");
        ASSERT_EQ_FLT(ab[3], 102.0F, 1.0e-5F,
                      "slangb_ preserves the upper padded band sentinel");
        ASSERT_EQ_FLT(work[4], 115.0F, 1.0e-5F,
                      "slangb_ preserves the trailing work padding");
    }
}

static void test_slangb_detects_invalid_norm_nonunit_padded_band_layout(void) {
    TEST_CASE("Detects an invalid norm selector in a non-unit padded band layout by returning zero");
    {
        char norm = 'Q';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        float ab[15] = {121.0F, 2.0F, 3.0F, 122.0F, 123.0F, -1.0F, 4.0F, -6.0F, 124.0F, 125.0F,
                        5.0F, 7.0F, 126.0F, 127.0F, 128.0F};
        float work[5] = {131.0F, 132.0F, 133.0F, 134.0F, 135.0F};

        float value = slangb_(&norm, &n, &kl, &ku, ab, &ldab, work);

        ASSERT_EQ_FLT(value, 0.0F, 1.0e-5F,
                      "slangb_ returns zero for an invalid norm selector");
        ASSERT_EQ_FLT(ab[8], 124.0F, 1.0e-5F,
                      "slangb_ preserves invalid-norm padded band storage");
        ASSERT_EQ_FLT(work[0], 131.0F, 1.0e-5F,
                      "slangb_ preserves the invalid-norm work buffer start");
    }
}

static void test_slangb_boundary_singleton_nonunit_padded_band_layout(void) {
    TEST_CASE("Boundary singleton in a non-unit padded band layout honors a lowercase selector and ignores trailing band padding");
    {
        char norm = 'm';
        int n = 1;
        int kl = 0;
        int ku = 0;
        int ldab = 3;
        float ab_storage[5] = {141.0F, -6.0F, 142.0F, 143.0F, 144.0F};
        float *ab = ab_storage + 1;
        float work[3] = {151.0F, 152.0F, 153.0F};

        float value = slangb_(&norm, &n, &kl, &ku, ab, &ldab, work);

        ASSERT_EQ_FLT(value, 6.0F, 1.0e-5F,
                      "slangb_ uses only the singleton active entry in the non-unit padded band layout");
        ASSERT_EQ_FLT(ab_storage[0], 141.0F, 1.0e-5F,
                      "slangb_ preserves the singleton leading sentinel");
        ASSERT_EQ_FLT(ab_storage[3], 143.0F, 1.0e-5F,
                      "slangb_ preserves the singleton trailing band padding");
    }
}

static void test_slangb_active_subset_frobenius_norm_nonunit_padded_band_layout(void) {
    TEST_CASE("Active subset in a non-unit padded band layout uses only active entries for the Frobenius norm");
    {
        char norm = 'F';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        float ab[15] = {161.0F, 2.0F, 3.0F, 162.0F, 163.0F, -1.0F, 4.0F, -6.0F, 164.0F, 165.0F,
                        5.0F, 7.0F, 166.0F, 167.0F, 168.0F};
        float work[5] = {171.0F, 172.0F, 173.0F, 174.0F, 175.0F};

        float value = slangb_(&norm, &n, &kl, &ku, ab, &ldab, work);

        ASSERT_EQ_FLT(value, sqrtf(140.0F), 1.0e-5F,
                      "slangb_ computes the active subset Frobenius norm in a non-unit padded band layout");
        ASSERT_EQ_FLT(ab[9], 165.0F, 1.0e-5F,
                      "slangb_ preserves Frobenius padded storage beyond the active subset");
        ASSERT_EQ_FLT(work[4], 175.0F, 1.0e-5F,
                      "slangb_ preserves the Frobenius work buffer tail");
    }
}

static void test_slangb_active_subset_max_norm_nonunit_padded_band_layout(void) {
    TEST_CASE("Active subset in a non-unit padded band layout uses only active entries for the max norm");
    {
        char norm = 'M';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        float ab[15] = {181.0F, 2.0F, 3.0F, 182.0F, 183.0F, -1.0F, 4.0F, -6.0F, 184.0F, 185.0F,
                        5.0F, 7.0F, 186.0F, 187.0F, 188.0F};
        float work[5] = {191.0F, 192.0F, 193.0F, 194.0F, 195.0F};

        float value = slangb_(&norm, &n, &kl, &ku, ab, &ldab, work);

        ASSERT_EQ_FLT(value, 7.0F, 1.0e-5F,
                      "slangb_ computes the active subset max norm in a non-unit padded band layout");
        ASSERT_EQ_FLT(ab[4], 183.0F, 1.0e-5F,
                      "slangb_ preserves max-norm padded storage above the active subset");
        ASSERT_EQ_FLT(work[2], 193.0F, 1.0e-5F,
                      "slangb_ preserves the max-norm work buffer interior padding");
    }
}

int main(void) {
    test_slangb_active_subset_one_norm_nonunit_padded_band_layout();
    test_slangb_active_subset_infinity_norm_nonunit_padded_band_layout();
    test_slangb_detects_invalid_norm_nonunit_padded_band_layout();
    test_slangb_boundary_singleton_nonunit_padded_band_layout();
    test_slangb_active_subset_frobenius_norm_nonunit_padded_band_layout();
    test_slangb_active_subset_max_norm_nonunit_padded_band_layout();
    print_test_summary("slangb_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}