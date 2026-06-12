/* Additional deterministic tests for clantr_. */
#include "../test_common.h"
#include <math.h>

#define FC(re, im) __builtin_complex((float)(re), (float)(im))

extern float clantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n,
                     const float _Complex *a, const int *lda, float *work);

static void test_clantr_upper_subset_nonunit_layout(void) {
    TEST_SUITE("clantr_ v2");

    TEST_CASE("Upper subset in a non-unit stride layout uses only the active subset for the one norm");
    {
        int m = 2;
        int n = 4;
        int lda = 4;
        float work[4] = {11.0F, 12.0F, 13.0F, 14.0F};
        float _Complex a[16] = {FC(1.0F, 0.0F), FC(50.0F, 0.0F), FC(91.0F, 0.0F), FC(92.0F, 0.0F),
                                FC(2.0F, 0.0F), FC(3.0F, 0.0F), FC(93.0F, 0.0F), FC(94.0F, 0.0F),
                                FC(4.0F, 0.0F), FC(5.0F, 0.0F), FC(95.0F, 0.0F), FC(96.0F, 0.0F),
                                FC(6.0F, 0.0F), FC(7.0F, 0.0F), FC(97.0F, 0.0F), FC(98.0F, 0.0F)};

        ASSERT_EQ_FLT(clantr_("1", "U", "N", &m, &n, a, &lda, work), 13.0F, 1.0e-5F,
                      "clantr_ computes the upper subset one norm in a non-unit stride layout");
        ASSERT_EQ_FLT(work[0], 11.0F, 1.0e-5F, "clantr_ preserves the upper subset work buffer start");
        ASSERT_EQ_FLT(work[3], 14.0F, 1.0e-5F, "clantr_ preserves the upper subset work buffer end");
    }
}

static void test_clantr_lower_subset_nonunit_layout(void) {
    TEST_CASE("Lower subset in a non-unit stride layout uses only the active subset for the infinity norm");
    {
        int m = 4;
        int n = 2;
        int lda = 5;
        float work[4] = {21.0F, 22.0F, 23.0F, 24.0F};
        float _Complex a[10] = {FC(1.0F, 0.0F), FC(2.0F, 0.0F), FC(3.0F, 0.0F), FC(4.0F, 0.0F), FC(90.0F, 0.0F),
                                FC(50.0F, 0.0F), FC(5.0F, 0.0F), FC(6.0F, 0.0F), FC(7.0F, 0.0F), FC(91.0F, 0.0F)};

        ASSERT_EQ_FLT(clantr_("I", "L", "N", &m, &n, a, &lda, work), 11.0F, 1.0e-5F,
                      "clantr_ computes the lower subset infinity norm in a non-unit stride layout");
        ASSERT_EQ_FLT(work[0], 21.0F, 1.0e-5F, "clantr_ preserves the lower subset work buffer start");
        ASSERT_EQ_FLT(work[3], 24.0F, 1.0e-5F, "clantr_ preserves the lower subset work buffer end");
    }
}

static void test_clantr_detects_invalid_norm_nonunit_layout(void) {
    TEST_CASE("Detects an invalid norm selector in a non-unit stride layout by falling back to the Frobenius norm");
    {
        int m = 3;
        int n = 3;
        int lda = 5;
        float work[3] = {31.0F, 32.0F, 33.0F};
        float _Complex a[15] = {FC(2.0F, 0.0F), FC(50.0F, 0.0F), FC(51.0F, 0.0F), FC(90.0F, 0.0F), FC(91.0F, 0.0F),
                                FC(3.0F, 0.0F), FC(4.0F, 0.0F), FC(52.0F, 0.0F), FC(92.0F, 0.0F), FC(93.0F, 0.0F),
                                FC(5.0F, 0.0F), FC(6.0F, 0.0F), FC(7.0F, 0.0F), FC(94.0F, 0.0F), FC(95.0F, 0.0F)};

        ASSERT_EQ_FLT(clantr_("Q", "U", "N", &m, &n, a, &lda, work), sqrtf(139.0F), 1.0e-5F,
                      "clantr_ uses the Frobenius fallback for an invalid norm selector");
        ASSERT_EQ_FLT(work[0], 31.0F, 1.0e-5F, "clantr_ preserves the invalid norm work buffer start");
        ASSERT_EQ_FLT(work[2], 33.0F, 1.0e-5F, "clantr_ preserves the invalid norm work buffer end");
    }
}

static void test_clantr_detects_invalid_uplo_nonunit_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit stride layout by using the lower active subset");
    {
        int m = 4;
        int n = 2;
        int lda = 5;
        float work[4] = {41.0F, 42.0F, 43.0F, 44.0F};
        float _Complex a[10] = {FC(1.0F, 0.0F), FC(2.0F, 0.0F), FC(3.0F, 0.0F), FC(4.0F, 0.0F), FC(90.0F, 0.0F),
                                FC(50.0F, 0.0F), FC(5.0F, 0.0F), FC(6.0F, 0.0F), FC(7.0F, 0.0F), FC(91.0F, 0.0F)};

        ASSERT_EQ_FLT(clantr_("M", "X", "N", &m, &n, a, &lda, work), 7.0F, 1.0e-5F,
                      "clantr_ ignores invalid upper entries and follows the lower subset path");
        ASSERT_EQ_FLT(work[0], 41.0F, 1.0e-5F, "clantr_ preserves the invalid uplo work buffer start");
        ASSERT_EQ_FLT(work[3], 44.0F, 1.0e-5F, "clantr_ preserves the invalid uplo work buffer end");
    }
}

int main(void) {
    srand(42);
    test_clantr_upper_subset_nonunit_layout();
    test_clantr_lower_subset_nonunit_layout();
    test_clantr_detects_invalid_norm_nonunit_layout();
    test_clantr_detects_invalid_uplo_nonunit_layout();
    print_test_summary("clantr_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}