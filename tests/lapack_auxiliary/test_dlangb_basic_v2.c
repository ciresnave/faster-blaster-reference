/* Additional deterministic tests for dlangb_. */
#include "../test_common.h"
#include <math.h>

extern double dlangb_(char *norm, int *n, int *kl, int *ku, double *ab, int *ldab, double *work);

static void test_dlangb_active_subset_one_norm_nonunit_padded_band_layout(void) {
    TEST_SUITE("dlangb_ v2");

    TEST_CASE("Active subset in a non-unit padded band layout uses only active entries for the one norm");
    {
        char norm = '1';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        double ab[15] = {81.0, 2.0, 3.0, 82.0, 83.0, -1.0, 4.0, -6.0, 84.0, 85.0,
                         5.0, 7.0, 86.0, 87.0, 88.0};
        double work[5] = {91.0, 92.0, 93.0, 94.0, 95.0};

        double value = dlangb_(&norm, &n, &kl, &ku, ab, &ldab, work);

        ASSERT_EQ_DBL(value, 12.0, 1.0e-12,
                      "dlangb_ computes the active subset one norm in a non-unit padded band layout");
        ASSERT_EQ_DBL(ab[0], 81.0, 1.0e-12,
                      "dlangb_ preserves the leading padded band sentinel");
        ASSERT_EQ_DBL(ab[14], 88.0, 1.0e-12,
                      "dlangb_ preserves the trailing padded band sentinel");
    }
}

static void test_dlangb_active_subset_infinity_norm_nonunit_padded_band_layout(void) {
    TEST_CASE("Active subset in a non-unit padded band layout uses only active entries for the infinity norm");
    {
        char norm = 'i';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        double ab[15] = {101.0, 2.0, 3.0, 102.0, 103.0, -1.0, 4.0, -6.0, 104.0, 105.0,
                         5.0, 7.0, 106.0, 107.0, 108.0};
        double work[5] = {111.0, 112.0, 113.0, 114.0, 115.0};

        double value = dlangb_(&norm, &n, &kl, &ku, ab, &ldab, work);

        ASSERT_EQ_DBL(value, 13.0, 1.0e-12,
                      "dlangb_ computes the active subset infinity norm in a non-unit padded band layout");
        ASSERT_EQ_DBL(ab[3], 102.0, 1.0e-12,
                      "dlangb_ preserves the upper padded band sentinel");
        ASSERT_EQ_DBL(work[4], 115.0, 1.0e-12,
                      "dlangb_ preserves the trailing work padding");
    }
}

static void test_dlangb_detects_invalid_norm_nonunit_padded_band_layout(void) {
    TEST_CASE("Detects an invalid norm selector in a non-unit padded band layout by returning zero");
    {
        char norm = 'Q';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        double ab[15] = {121.0, 2.0, 3.0, 122.0, 123.0, -1.0, 4.0, -6.0, 124.0, 125.0,
                         5.0, 7.0, 126.0, 127.0, 128.0};
        double work[5] = {131.0, 132.0, 133.0, 134.0, 135.0};

        double value = dlangb_(&norm, &n, &kl, &ku, ab, &ldab, work);

        ASSERT_EQ_DBL(value, 0.0, 1.0e-12,
                      "dlangb_ returns zero for an invalid norm selector");
        ASSERT_EQ_DBL(ab[8], 124.0, 1.0e-12,
                      "dlangb_ preserves invalid-norm padded band storage");
        ASSERT_EQ_DBL(work[0], 131.0, 1.0e-12,
                      "dlangb_ preserves the invalid-norm work buffer start");
    }
}

static void test_dlangb_boundary_singleton_nonunit_padded_band_layout(void) {
    TEST_CASE("Boundary singleton in a non-unit padded band layout honors a lowercase selector and ignores trailing band padding");
    {
        char norm = 'm';
        int n = 1;
        int kl = 0;
        int ku = 0;
        int ldab = 3;
        double ab_storage[5] = {141.0, -6.0, 142.0, 143.0, 144.0};
        double *ab = ab_storage + 1;
        double work[3] = {151.0, 152.0, 153.0};

        double value = dlangb_(&norm, &n, &kl, &ku, ab, &ldab, work);

        ASSERT_EQ_DBL(value, 6.0, 1.0e-12,
                      "dlangb_ uses only the singleton active entry in the non-unit padded band layout");
        ASSERT_EQ_DBL(ab_storage[0], 141.0, 1.0e-12,
                      "dlangb_ preserves the singleton leading sentinel");
        ASSERT_EQ_DBL(ab_storage[3], 143.0, 1.0e-12,
                      "dlangb_ preserves the singleton trailing band padding");
    }
}

static void test_dlangb_active_subset_frobenius_norm_nonunit_padded_band_layout(void) {
    TEST_CASE("Active subset in a non-unit padded band layout uses only active entries for the Frobenius norm");
    {
        char norm = 'F';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        double ab[15] = {161.0, 2.0, 3.0, 162.0, 163.0, -1.0, 4.0, -6.0, 164.0, 165.0,
                         5.0, 7.0, 166.0, 167.0, 168.0};
        double work[5] = {171.0, 172.0, 173.0, 174.0, 175.0};

        double value = dlangb_(&norm, &n, &kl, &ku, ab, &ldab, work);

        ASSERT_EQ_DBL(value, sqrt(140.0), 1.0e-12,
                      "dlangb_ computes the active subset Frobenius norm in a non-unit padded band layout");
        ASSERT_EQ_DBL(ab[9], 165.0, 1.0e-12,
                      "dlangb_ preserves Frobenius padded storage beyond the active subset");
        ASSERT_EQ_DBL(work[4], 175.0, 1.0e-12,
                      "dlangb_ preserves the Frobenius work buffer tail");
    }
}

static void test_dlangb_active_subset_max_norm_nonunit_padded_band_layout(void) {
    TEST_CASE("Active subset in a non-unit padded band layout uses only active entries for the max norm");
    {
        char norm = 'M';
        int n = 3;
        int kl = 1;
        int ku = 1;
        int ldab = 5;
        double ab[15] = {181.0, 2.0, 3.0, 182.0, 183.0, -1.0, 4.0, -6.0, 184.0, 185.0,
                         5.0, 7.0, 186.0, 187.0, 188.0};
        double work[5] = {191.0, 192.0, 193.0, 194.0, 195.0};

        double value = dlangb_(&norm, &n, &kl, &ku, ab, &ldab, work);

        ASSERT_EQ_DBL(value, 7.0, 1.0e-12,
                      "dlangb_ computes the active subset max norm in a non-unit padded band layout");
        ASSERT_EQ_DBL(ab[4], 183.0, 1.0e-12,
                      "dlangb_ preserves max-norm padded storage above the active subset");
        ASSERT_EQ_DBL(work[2], 193.0, 1.0e-12,
                      "dlangb_ preserves the max-norm work buffer interior padding");
    }
}

int main(void) {
    test_dlangb_active_subset_one_norm_nonunit_padded_band_layout();
    test_dlangb_active_subset_infinity_norm_nonunit_padded_band_layout();
    test_dlangb_detects_invalid_norm_nonunit_padded_band_layout();
    test_dlangb_boundary_singleton_nonunit_padded_band_layout();
    test_dlangb_active_subset_frobenius_norm_nonunit_padded_band_layout();
    test_dlangb_active_subset_max_norm_nonunit_padded_band_layout();
    print_test_summary("dlangb_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}