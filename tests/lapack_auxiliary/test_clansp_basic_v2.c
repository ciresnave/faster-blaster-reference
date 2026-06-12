/* Additional deterministic tests for clansp_. */
#include "../test_common.h"
#include <math.h>

#define FC(re, im) __builtin_complex((float)(re), (float)(im))

extern float clansp_(char *norm, char *uplo, int *n, float _Complex *ap, float *work);

static void test_clansp_upper_subset_nonunit_packed_layout(void) {
    TEST_SUITE("clansp_ v2");

    TEST_CASE("Upper active subset in a non-unit packed layout uses only active entries for the one norm");
    {
        char norm = '1';
        char uplo = 'U';
        int n = 3;
        float _Complex ap[6] = {FC(1.0F, 0.0F), FC(2.0F, 0.0F), FC(3.0F, 0.0F),
                                FC(4.0F, 0.0F), FC(5.0F, 0.0F), FC(6.0F, 0.0F)};
        float work[5] = {101.0F, 102.0F, 103.0F, 201.0F, 202.0F};

        float value = clansp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_FLT(value, 15.0F, 1.0e-5F,
                      "clansp_ computes the upper active subset one norm");
        ASSERT_EQ_FLT(work[3], 201.0F, 1.0e-5F,
                      "clansp_ preserves non-unit packed layout trailing work");
        ASSERT_EQ_FLT(work[4], 202.0F, 1.0e-5F,
                      "clansp_ preserves the final upper subset trailing work entry");
    }
}

static void test_clansp_lower_subset_nonunit_packed_layout(void) {
    TEST_CASE("Lower active subset in a non-unit packed layout uses only active entries for the infinity norm");
    {
        char norm = 'I';
        char uplo = 'L';
        int n = 3;
        float _Complex ap[6] = {FC(1.0F, 0.0F), FC(2.0F, 0.0F), FC(3.0F, 0.0F),
                                FC(4.0F, 0.0F), FC(5.0F, 0.0F), FC(6.0F, 0.0F)};
        float work[5] = {111.0F, 112.0F, 113.0F, 211.0F, 212.0F};

        float value = clansp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_FLT(value, 14.0F, 1.0e-5F,
                      "clansp_ computes the lower active subset infinity norm");
        ASSERT_EQ_FLT(work[3], 211.0F, 1.0e-5F,
                      "clansp_ preserves lower subset trailing work");
        ASSERT_EQ_FLT(work[4], 212.0F, 1.0e-5F,
                      "clansp_ preserves the final lower subset trailing work entry");
    }
}

static void test_clansp_detects_invalid_norm_nonunit_packed_layout(void) {
    TEST_CASE("Detects an invalid norm selector in a non-unit packed layout by falling back to the Frobenius norm");
    {
        char norm = 'Q';
        char uplo = 'U';
        int n = 3;
        float _Complex ap[6] = {FC(2.0F, 0.0F), FC(3.0F, 0.0F), FC(4.0F, 0.0F),
                                FC(5.0F, 0.0F), FC(6.0F, 0.0F), FC(7.0F, 0.0F)};
        float work[5] = {121.0F, 122.0F, 123.0F, 221.0F, 222.0F};

        float value = clansp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_FLT(value, sqrtf(209.0F), 1.0e-5F,
                      "clansp_ uses the Frobenius fallback for an invalid norm selector");
        ASSERT_EQ_FLT(work[0], 121.0F, 1.0e-5F,
                      "clansp_ preserves the invalid norm work buffer start");
        ASSERT_EQ_FLT(work[4], 222.0F, 1.0e-5F,
                      "clansp_ preserves the invalid norm work buffer end");
    }
}

static void test_clansp_detects_invalid_uplo_nonunit_packed_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit packed layout by using the lower active subset");
    {
        char norm = 'O';
        char uplo = 'X';
        int n = 3;
        float _Complex ap[6] = {FC(1.0F, 0.0F), FC(2.0F, 0.0F), FC(3.0F, 0.0F),
                                FC(4.0F, 0.0F), FC(5.0F, 0.0F), FC(6.0F, 0.0F)};
        float work[5] = {131.0F, 132.0F, 133.0F, 231.0F, 232.0F};

        float value = clansp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_FLT(value, 14.0F, 1.0e-5F,
                      "clansp_ follows the lower active subset path for an invalid uplo selector");
        ASSERT_EQ_FLT(work[3], 231.0F, 1.0e-5F,
                      "clansp_ preserves the invalid uplo trailing work");
        ASSERT_EQ_FLT(work[4], 232.0F, 1.0e-5F,
                      "clansp_ preserves the final invalid uplo trailing work entry");
    }
}

static void test_clansp_lowercase_selectors_nonunit_packed_layout(void) {
    TEST_CASE("Lowercase selectors in a non-unit packed layout compute the upper active subset max norm");
    {
        char norm = 'm';
        char uplo = 'u';
        int n = 2;
        float _Complex ap[3] = {FC(1.0F, 0.0F), FC(-4.0F, 0.0F), FC(2.0F, 0.0F)};
        float work[4] = {141.0F, 142.0F, 241.0F, 242.0F};

        float value = clansp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_FLT(value, 4.0F, 1.0e-5F,
                      "clansp_ honors lowercase selectors for the upper active subset max norm");
        ASSERT_EQ_FLT(work[0], 141.0F, 1.0e-5F,
                      "clansp_ preserves the lowercase selector work buffer start");
        ASSERT_EQ_FLT(work[3], 242.0F, 1.0e-5F,
                      "clansp_ preserves the lowercase selector work buffer end");
    }
}

int main(void) {
    test_clansp_upper_subset_nonunit_packed_layout();
    test_clansp_lower_subset_nonunit_packed_layout();
    test_clansp_detects_invalid_norm_nonunit_packed_layout();
    test_clansp_detects_invalid_uplo_nonunit_packed_layout();
    test_clansp_lowercase_selectors_nonunit_packed_layout();
    print_test_summary("clansp_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}