/* Additional deterministic tests for clanhb_. */
#include "../test_common.h"
#include <math.h>

#define FC(re, im) __builtin_complex((float)(re), (float)(im))

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern float clanhb_(char *norm, char *uplo, int *n, int *k, float _Complex *ab, int *ldab, float *work);

static void test_clanhb_upper_subset_nonunit_band_layout(void) {
    TEST_SUITE("clanhb_ v2");

    TEST_CASE("Upper active subset in a non-unit band layout uses only active entries for the one norm");
    {
        char norm = '1';
        char uplo = 'U';
        int n = 3;
        int k = 1;
        int ldab = 4;
        float _Complex ab[12] = {FC(91.0F, 0.0F), FC(1.0F, 71.0F), FC(92.0F, 0.0F), FC(93.0F, 0.0F),
                                 FC(2.0F, 0.0F), FC(3.0F, 72.0F), FC(94.0F, 0.0F), FC(95.0F, 0.0F),
                                 FC(4.0F, 0.0F), FC(5.0F, 73.0F), FC(96.0F, 0.0F), FC(97.0F, 0.0F)};
        float work[5] = {101.0F, 102.0F, 103.0F, 201.0F, 202.0F};

        float value = clanhb_(&norm, &uplo, &n, &k, ab, &ldab, work);

        ASSERT_EQ_FLT(value, 9.0F, 1.0e-5F,
                      "clanhb_ computes the upper active subset one norm");
        ASSERT_EQ_FLT(work[3], 201.0F, 1.0e-5F,
                      "clanhb_ preserves non-unit band layout trailing work");
        ASSERT_EQ_FLT(work[4], 202.0F, 1.0e-5F,
                      "clanhb_ preserves the final upper subset trailing work entry");
    }
}

static void test_clanhb_lower_subset_nonunit_band_layout(void) {
    TEST_CASE("Lower active subset in a non-unit band layout uses only active entries for the infinity norm");
    {
        char norm = 'I';
        char uplo = 'L';
        int n = 3;
        int k = 1;
        int ldab = 4;
        float _Complex ab[12] = {FC(1.0F, 71.0F), FC(2.0F, 0.0F), FC(91.0F, 0.0F), FC(92.0F, 0.0F),
                                 FC(3.0F, 72.0F), FC(4.0F, 0.0F), FC(93.0F, 0.0F), FC(94.0F, 0.0F),
                                 FC(5.0F, 73.0F), FC(95.0F, 0.0F), FC(96.0F, 0.0F), FC(97.0F, 0.0F)};
        float work[5] = {111.0F, 112.0F, 113.0F, 211.0F, 212.0F};

        float value = clanhb_(&norm, &uplo, &n, &k, ab, &ldab, work);

        ASSERT_EQ_FLT(value, 9.0F, 1.0e-5F,
                      "clanhb_ computes the lower active subset infinity norm");
        ASSERT_EQ_FLT(work[3], 211.0F, 1.0e-5F,
                      "clanhb_ preserves lower subset trailing work");
        ASSERT_EQ_FLT(work[4], 212.0F, 1.0e-5F,
                      "clanhb_ preserves the final lower subset trailing work entry");
    }
}

static void test_clanhb_detects_invalid_norm_nonunit_band_layout(void) {
    TEST_CASE("Detects an invalid norm selector in a non-unit band layout by returning zero");
    {
        char norm = 'Q';
        char uplo = 'U';
        int n = 3;
        int k = 1;
        int ldab = 4;
        float _Complex ab[12] = {FC(81.0F, 0.0F), FC(1.0F, 61.0F), FC(82.0F, 0.0F), FC(83.0F, 0.0F),
                                 FC(2.0F, 0.0F), FC(3.0F, 62.0F), FC(84.0F, 0.0F), FC(85.0F, 0.0F),
                                 FC(4.0F, 0.0F), FC(5.0F, 63.0F), FC(86.0F, 0.0F), FC(87.0F, 0.0F)};
        float work[5] = {121.0F, 122.0F, 123.0F, 221.0F, 222.0F};

        float value = clanhb_(&norm, &uplo, &n, &k, ab, &ldab, work);

        ASSERT_EQ_FLT(value, 0.0F, 1.0e-5F,
                      "clanhb_ returns zero for an invalid norm selector");
        ASSERT_EQ_FLT(work[0], 121.0F, 1.0e-5F,
                      "clanhb_ preserves the invalid norm work buffer start");
        ASSERT_EQ_FLT(work[4], 222.0F, 1.0e-5F,
                      "clanhb_ preserves the invalid norm work buffer end");
    }
}

static void test_clanhb_detects_invalid_uplo_nonunit_band_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit band layout by using the lower active subset");
    {
        char norm = 'O';
        char uplo = 'X';
        int n = 3;
        int k = 1;
        int ldab = 4;
        float _Complex ab[12] = {FC(1.0F, 71.0F), FC(2.0F, 0.0F), FC(71.0F, 0.0F), FC(72.0F, 0.0F),
                                 FC(3.0F, 72.0F), FC(4.0F, 0.0F), FC(73.0F, 0.0F), FC(74.0F, 0.0F),
                                 FC(5.0F, 73.0F), FC(75.0F, 0.0F), FC(76.0F, 0.0F), FC(77.0F, 0.0F)};
        float work[5] = {131.0F, 132.0F, 133.0F, 231.0F, 232.0F};

        float value = clanhb_(&norm, &uplo, &n, &k, ab, &ldab, work);

        ASSERT_EQ_FLT(value, 9.0F, 1.0e-5F,
                      "clanhb_ follows the lower active subset path for an invalid uplo selector");
        ASSERT_EQ_FLT(work[3], 231.0F, 1.0e-5F,
                      "clanhb_ preserves the invalid uplo trailing work");
        ASSERT_EQ_FLT(work[4], 232.0F, 1.0e-5F,
                      "clanhb_ preserves the final invalid uplo trailing work entry");
    }
}

static void test_clanhb_lowercase_selectors_nonunit_band_layout(void) {
    TEST_CASE("Lowercase selectors in a non-unit band layout compute the upper active subset max norm");
    {
        char norm = 'm';
        char uplo = 'u';
        int n = 2;
        int k = 1;
        int ldab = 4;
        float _Complex ab[8] = {FC(61.0F, 0.0F), FC(1.0F, 51.0F), FC(62.0F, 0.0F), FC(63.0F, 0.0F),
                                FC(-4.0F, 0.0F), FC(2.0F, 52.0F), FC(64.0F, 0.0F), FC(65.0F, 0.0F)};
        float work[4] = {141.0F, 142.0F, 241.0F, 242.0F};

        float value = clanhb_(&norm, &uplo, &n, &k, ab, &ldab, work);

        ASSERT_EQ_FLT(value, 4.0F, 1.0e-5F,
                      "clanhb_ honors lowercase selectors for the upper active subset max norm");
        ASSERT_EQ_FLT(work[0], 141.0F, 1.0e-5F,
                      "clanhb_ preserves the lowercase selector work buffer start");
        ASSERT_EQ_FLT(work[3], 242.0F, 1.0e-5F,
                      "clanhb_ preserves the lowercase selector work buffer end");
    }
}

int main(void) {
    test_clanhb_upper_subset_nonunit_band_layout();
    test_clanhb_lower_subset_nonunit_band_layout();
    test_clanhb_detects_invalid_norm_nonunit_band_layout();
    test_clanhb_detects_invalid_uplo_nonunit_band_layout();
    test_clanhb_lowercase_selectors_nonunit_band_layout();
    print_test_summary("clanhb_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}