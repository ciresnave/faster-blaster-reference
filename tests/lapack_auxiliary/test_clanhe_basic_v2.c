/* Additional deterministic tests for clanhe_. */
#include "../test_common.h"

#define FC(re, im) __builtin_complex((float)(re), (float)(im))

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern float clanhe_(char *norm, char *uplo, int *n, float _Complex *a, int *lda, float *work);

static void test_clanhe_upper_subset_nonunit_leading_dimension_layout(void) {
    TEST_SUITE("clanhe_ v2");

    TEST_CASE("Upper active subset in a non-unit leading-dimension layout uses only active entries for the one norm");
    {
        char norm = '1';
        char uplo = 'U';
        int n = 3;
        int lda = 5;
        float _Complex a[15] = {FC(1.0F, 71.0F), FC(81.0F, 0.0F), FC(82.0F, 0.0F), FC(83.0F, 0.0F),
                                FC(84.0F, 0.0F), FC(2.0F, 0.0F), FC(3.0F, 72.0F), FC(85.0F, 0.0F),
                                FC(86.0F, 0.0F), FC(87.0F, 0.0F), FC(-4.0F, 0.0F), FC(0.0F, 1.0F),
                                FC(4.0F, 73.0F), FC(88.0F, 0.0F), FC(89.0F, 0.0F)};
        float work[5] = {101.0F, 102.0F, 103.0F, 201.0F, 202.0F};

        float value = clanhe_(&norm, &uplo, &n, a, &lda, work);

        ASSERT_EQ_FLT(value, 9.0F, 1.0e-5F,
                      "clanhe_ computes the upper active subset one norm");
        ASSERT_EQ_FLT(work[3], 201.0F, 1.0e-5F,
                      "clanhe_ preserves non-unit leading-dimension trailing work");
        ASSERT_EQ_FLT(work[4], 202.0F, 1.0e-5F,
                      "clanhe_ preserves the final upper subset trailing work entry");
        ASSERT_EQ_FLT(crealf(a[7]), 85.0F, 1.0e-5F,
                      "clanhe_ leaves ignored upper-layout lower-triangle storage unchanged");
    }
}

static void test_clanhe_lower_subset_nonunit_leading_dimension_layout(void) {
    TEST_CASE("Lower active subset in a non-unit leading-dimension layout uses only active entries for the infinity norm");
    {
        char norm = 'I';
        char uplo = 'L';
        int n = 3;
        int lda = 5;
        float _Complex a[15] = {FC(1.0F, 71.0F), FC(2.0F, 0.0F), FC(-4.0F, 0.0F), FC(81.0F, 0.0F),
                                FC(82.0F, 0.0F), FC(91.0F, 0.0F), FC(3.0F, 72.0F), FC(0.0F, 1.0F),
                                FC(83.0F, 0.0F), FC(84.0F, 0.0F), FC(92.0F, 0.0F), FC(93.0F, 0.0F),
                                FC(4.0F, 73.0F), FC(85.0F, 0.0F), FC(86.0F, 0.0F)};
        float work[5] = {111.0F, 112.0F, 113.0F, 211.0F, 212.0F};

        float value = clanhe_(&norm, &uplo, &n, a, &lda, work);

        ASSERT_EQ_FLT(value, 9.0F, 1.0e-5F,
                      "clanhe_ computes the lower active subset infinity norm");
        ASSERT_EQ_FLT(work[3], 211.0F, 1.0e-5F,
                      "clanhe_ preserves lower subset trailing work");
        ASSERT_EQ_FLT(work[4], 212.0F, 1.0e-5F,
                      "clanhe_ preserves the final lower subset trailing work entry");
        ASSERT_EQ_FLT(crealf(a[5]), 91.0F, 1.0e-5F,
                      "clanhe_ leaves ignored lower-layout upper-triangle storage unchanged");
    }
}

static void test_clanhe_detects_invalid_norm_nonunit_leading_dimension_layout(void) {
    TEST_CASE("Detects an invalid norm selector in a non-unit leading-dimension layout by returning zero");
    {
        char norm = 'Q';
        char uplo = 'U';
        int n = 3;
        int lda = 5;
        float _Complex a[15] = {FC(1.0F, 61.0F), FC(71.0F, 0.0F), FC(72.0F, 0.0F), FC(73.0F, 0.0F),
                                FC(74.0F, 0.0F), FC(2.0F, 0.0F), FC(3.0F, 62.0F), FC(75.0F, 0.0F),
                                FC(76.0F, 0.0F), FC(77.0F, 0.0F), FC(-4.0F, 0.0F), FC(0.0F, 1.0F),
                                FC(4.0F, 63.0F), FC(78.0F, 0.0F), FC(79.0F, 0.0F)};
        float work[5] = {121.0F, 122.0F, 123.0F, 221.0F, 222.0F};

        float value = clanhe_(&norm, &uplo, &n, a, &lda, work);

        ASSERT_EQ_FLT(value, 0.0F, 1.0e-5F,
                      "clanhe_ returns zero for an invalid norm selector");
        ASSERT_EQ_FLT(work[0], 121.0F, 1.0e-5F,
                      "clanhe_ preserves the invalid norm work buffer start");
        ASSERT_EQ_FLT(work[4], 222.0F, 1.0e-5F,
                      "clanhe_ preserves the invalid norm work buffer end");
        ASSERT_EQ_FLT(crealf(a[7]), 75.0F, 1.0e-5F,
                      "clanhe_ leaves invalid norm ignored storage unchanged");
    }
}

static void test_clanhe_detects_invalid_uplo_nonunit_leading_dimension_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit leading-dimension layout by using the lower active subset");
    {
        char norm = 'O';
        char uplo = 'X';
        int n = 3;
        int lda = 5;
        float _Complex a[15] = {FC(1.0F, 71.0F), FC(2.0F, 0.0F), FC(-4.0F, 0.0F), FC(81.0F, 0.0F),
                                FC(82.0F, 0.0F), FC(91.0F, 0.0F), FC(3.0F, 72.0F), FC(0.0F, 1.0F),
                                FC(83.0F, 0.0F), FC(84.0F, 0.0F), FC(92.0F, 0.0F), FC(93.0F, 0.0F),
                                FC(4.0F, 73.0F), FC(85.0F, 0.0F), FC(86.0F, 0.0F)};
        float work[5] = {131.0F, 132.0F, 133.0F, 231.0F, 232.0F};

        float value = clanhe_(&norm, &uplo, &n, a, &lda, work);

        ASSERT_EQ_FLT(value, 9.0F, 1.0e-5F,
                      "clanhe_ follows the lower active subset path for an invalid uplo selector");
        ASSERT_EQ_FLT(work[3], 231.0F, 1.0e-5F,
                      "clanhe_ preserves the invalid uplo trailing work");
        ASSERT_EQ_FLT(work[4], 232.0F, 1.0e-5F,
                      "clanhe_ preserves the final invalid uplo trailing work entry");
        ASSERT_EQ_FLT(crealf(a[5]), 91.0F, 1.0e-5F,
                      "clanhe_ leaves invalid uplo ignored storage unchanged");
    }
}

static void test_clanhe_boundary_singleton_nonunit_leading_dimension_layout(void) {
    TEST_CASE("Boundary singleton in a non-unit leading-dimension layout honors lowercase selectors and ignores the diagonal imaginary part for the max norm");
    {
        char norm = 'm';
        char uplo = 'u';
        int n = 1;
        int lda = 3;
        float _Complex a[3] = {FC(-6.0F, 8.0F), FC(91.0F, 0.0F), FC(92.0F, 0.0F)};
        float work[3] = {141.0F, 241.0F, 242.0F};

        float value = clanhe_(&norm, &uplo, &n, a, &lda, work);

        ASSERT_EQ_FLT(value, 6.0F, 1.0e-5F,
                      "clanhe_ ignores the singleton diagonal imaginary part");
        ASSERT_EQ_FLT(work[0], 141.0F, 1.0e-5F,
                      "clanhe_ preserves the boundary work buffer start");
        ASSERT_EQ_FLT(work[2], 242.0F, 1.0e-5F,
                      "clanhe_ preserves the boundary work buffer end");
        ASSERT_EQ_FLT(crealf(a[1]), 91.0F, 1.0e-5F,
                      "clanhe_ leaves boundary padding unchanged");
    }
}

int main(void) {
    test_clanhe_upper_subset_nonunit_leading_dimension_layout();
    test_clanhe_lower_subset_nonunit_leading_dimension_layout();
    test_clanhe_detects_invalid_norm_nonunit_leading_dimension_layout();
    test_clanhe_detects_invalid_uplo_nonunit_leading_dimension_layout();
    test_clanhe_boundary_singleton_nonunit_leading_dimension_layout();
    print_test_summary("clanhe_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}