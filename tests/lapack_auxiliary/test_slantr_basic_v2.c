/* Additional deterministic tests for slantr_. */
#include "../test_common.h"
#include <math.h>

extern float slantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n, const float *a,
                     const int *lda, float *work);

static void test_slantr_upper_subset_nonunit_layout(void) {
    TEST_SUITE("slantr_ v2");

    TEST_CASE("Upper subset in a non-unit stride layout uses only the active subset for the one norm");
    {
        int m = 2;
        int n = 4;
        int lda = 4;
        float work[4] = {11.0F, 12.0F, 13.0F, 14.0F};
        float a[16] = {1.0F, 50.0F, 91.0F, 92.0F, 2.0F, 3.0F, 93.0F, 94.0F,
                       4.0F, 5.0F, 95.0F, 96.0F, 6.0F, 7.0F, 97.0F, 98.0F};

        ASSERT_EQ_FLT(slantr_("1", "U", "N", &m, &n, a, &lda, work), 13.0F, 1.0e-5F,
                      "slantr_ computes the upper subset one norm in a non-unit stride layout");
        ASSERT_EQ_FLT(work[0], 11.0F, 1.0e-5F, "slantr_ preserves the upper subset work buffer start");
        ASSERT_EQ_FLT(work[3], 14.0F, 1.0e-5F, "slantr_ preserves the upper subset work buffer end");
    }
}

static void test_slantr_lower_subset_nonunit_layout(void) {
    TEST_CASE("Lower subset in a non-unit stride layout uses only the active subset for the infinity norm");
    {
        int m = 4;
        int n = 2;
        int lda = 5;
        float work[4] = {21.0F, 22.0F, 23.0F, 24.0F};
        float a[10] = {1.0F, 2.0F, 3.0F, 4.0F, 90.0F, 50.0F, 5.0F, 6.0F, 7.0F, 91.0F};

        ASSERT_EQ_FLT(slantr_("I", "L", "N", &m, &n, a, &lda, work), 11.0F, 1.0e-5F,
                      "slantr_ computes the lower subset infinity norm in a non-unit stride layout");
        ASSERT_EQ_FLT(work[0], 21.0F, 1.0e-5F, "slantr_ preserves the lower subset work buffer start");
        ASSERT_EQ_FLT(work[3], 24.0F, 1.0e-5F, "slantr_ preserves the lower subset work buffer end");
    }
}

static void test_slantr_detects_invalid_norm_nonunit_layout(void) {
    TEST_CASE("Detects an invalid norm selector in a non-unit stride layout by falling back to the Frobenius norm");
    {
        int m = 3;
        int n = 3;
        int lda = 5;
        float work[3] = {31.0F, 32.0F, 33.0F};
        float a[15] = {2.0F, 50.0F, 51.0F, 90.0F, 91.0F, 3.0F, 4.0F, 52.0F, 92.0F, 93.0F,
                       5.0F, 6.0F, 7.0F, 94.0F, 95.0F};

        ASSERT_EQ_FLT(slantr_("Q", "U", "N", &m, &n, a, &lda, work), sqrtf(139.0F), 1.0e-5F,
                      "slantr_ uses the Frobenius fallback for an invalid norm selector");
        ASSERT_EQ_FLT(work[0], 31.0F, 1.0e-5F, "slantr_ preserves the invalid norm work buffer start");
        ASSERT_EQ_FLT(work[2], 33.0F, 1.0e-5F, "slantr_ preserves the invalid norm work buffer end");
    }
}

static void test_slantr_detects_invalid_uplo_nonunit_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit stride layout by using the lower active subset");
    {
        int m = 4;
        int n = 2;
        int lda = 5;
        float work[4] = {41.0F, 42.0F, 43.0F, 44.0F};
        float a[10] = {1.0F, 2.0F, 3.0F, 4.0F, 90.0F, 50.0F, 5.0F, 6.0F, 7.0F, 91.0F};

        ASSERT_EQ_FLT(slantr_("M", "X", "N", &m, &n, a, &lda, work), 7.0F, 1.0e-5F,
                      "slantr_ ignores invalid upper entries and follows the lower subset path");
        ASSERT_EQ_FLT(work[0], 41.0F, 1.0e-5F, "slantr_ preserves the invalid uplo work buffer start");
        ASSERT_EQ_FLT(work[3], 44.0F, 1.0e-5F, "slantr_ preserves the invalid uplo work buffer end");
    }
}

int main(void) {
    srand(42);
    test_slantr_upper_subset_nonunit_layout();
    test_slantr_lower_subset_nonunit_layout();
    test_slantr_detects_invalid_norm_nonunit_layout();
    test_slantr_detects_invalid_uplo_nonunit_layout();
    print_test_summary("slantr_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}