/* Additional deterministic tests for clanhp_. */
#include "../test_common.h"

#define FC(re, im) __builtin_complex((float)(re), (float)(im))

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern float clanhp_(char *norm, char *uplo, int *n, float _Complex *ap, float *work);

static void test_clanhp_upper_subset_nonunit_packed_layout(void) {
    TEST_SUITE("clanhp_ v2");

    TEST_CASE("Upper active subset in a non-unit packed layout uses only active entries for the one norm");
    {
        char norm = '1';
        char uplo = 'U';
        int n = 3;
        float _Complex storage[8] = {FC(70.0F, 0.0F), FC(1.0F, 71.0F), FC(2.0F, 0.0F), FC(3.0F, 72.0F),
                                     FC(-4.0F, 0.0F), FC(0.0F, 1.0F), FC(4.0F, 73.0F), FC(71.0F, 0.0F)};
        float _Complex *ap = storage + 1;
        float work[5] = {101.0F, 102.0F, 103.0F, 201.0F, 202.0F};

        float value = clanhp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_FLT(value, 9.0F, 1.0e-5F,
                      "clanhp_ computes the upper active subset one norm");
        ASSERT_EQ_FLT(work[3], 201.0F, 1.0e-5F,
                      "clanhp_ preserves non-unit packed trailing work");
        ASSERT_EQ_FLT(work[4], 202.0F, 1.0e-5F,
                      "clanhp_ preserves the final upper subset trailing work entry");
        ASSERT_EQ_FLT(crealf(storage[0]), 70.0F, 1.0e-5F,
                      "clanhp_ leaves the leading packed sentinel unchanged");
        ASSERT_EQ_FLT(crealf(storage[7]), 71.0F, 1.0e-5F,
                      "clanhp_ leaves the trailing packed sentinel unchanged");
    }
}

static void test_clanhp_lower_subset_nonunit_packed_layout(void) {
    TEST_CASE("Lower active subset in a non-unit packed layout uses only active entries for the infinity norm");
    {
        char norm = 'I';
        char uplo = 'L';
        int n = 3;
        float _Complex storage[8] = {FC(80.0F, 0.0F), FC(1.0F, 71.0F), FC(2.0F, 0.0F), FC(-4.0F, 0.0F),
                                     FC(3.0F, 72.0F), FC(0.0F, 1.0F), FC(4.0F, 73.0F), FC(81.0F, 0.0F)};
        float _Complex *ap = storage + 1;
        float work[5] = {111.0F, 112.0F, 113.0F, 211.0F, 212.0F};

        float value = clanhp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_FLT(value, 9.0F, 1.0e-5F,
                      "clanhp_ computes the lower active subset infinity norm");
        ASSERT_EQ_FLT(work[3], 211.0F, 1.0e-5F,
                      "clanhp_ preserves lower subset trailing work");
        ASSERT_EQ_FLT(work[4], 212.0F, 1.0e-5F,
                      "clanhp_ preserves the final lower subset trailing work entry");
        ASSERT_EQ_FLT(crealf(storage[0]), 80.0F, 1.0e-5F,
                      "clanhp_ leaves the lower packed leading sentinel unchanged");
        ASSERT_EQ_FLT(crealf(storage[7]), 81.0F, 1.0e-5F,
                      "clanhp_ leaves the lower packed trailing sentinel unchanged");
    }
}

static void test_clanhp_detects_invalid_norm_nonunit_packed_layout(void) {
    TEST_CASE("Detects an invalid norm selector in a non-unit packed layout by returning zero");
    {
        char norm = 'Q';
        char uplo = 'U';
        int n = 3;
        float _Complex storage[8] = {FC(90.0F, 0.0F), FC(1.0F, 61.0F), FC(2.0F, 0.0F), FC(3.0F, 62.0F),
                                     FC(-4.0F, 0.0F), FC(0.0F, 1.0F), FC(4.0F, 63.0F), FC(91.0F, 0.0F)};
        float _Complex *ap = storage + 1;
        float work[5] = {121.0F, 122.0F, 123.0F, 221.0F, 222.0F};

        float value = clanhp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_FLT(value, 0.0F, 1.0e-5F,
                      "clanhp_ returns zero for an invalid norm selector");
        ASSERT_EQ_FLT(work[0], 121.0F, 1.0e-5F,
                      "clanhp_ preserves the invalid norm work buffer start");
        ASSERT_EQ_FLT(work[4], 222.0F, 1.0e-5F,
                      "clanhp_ preserves the invalid norm work buffer end");
        ASSERT_EQ_FLT(crealf(storage[0]), 90.0F, 1.0e-5F,
                      "clanhp_ leaves the invalid norm leading sentinel unchanged");
        ASSERT_EQ_FLT(crealf(storage[7]), 91.0F, 1.0e-5F,
                      "clanhp_ leaves the invalid norm trailing sentinel unchanged");
    }
}

static void test_clanhp_detects_invalid_uplo_nonunit_packed_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit packed layout by using the lower active subset");
    {
        char norm = 'O';
        char uplo = 'X';
        int n = 3;
        float _Complex storage[8] = {FC(100.0F, 0.0F), FC(1.0F, 71.0F), FC(2.0F, 0.0F), FC(-4.0F, 0.0F),
                                     FC(3.0F, 72.0F), FC(0.0F, 1.0F), FC(4.0F, 73.0F), FC(101.0F, 0.0F)};
        float _Complex *ap = storage + 1;
        float work[5] = {131.0F, 132.0F, 133.0F, 231.0F, 232.0F};

        float value = clanhp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_FLT(value, 9.0F, 1.0e-5F,
                      "clanhp_ follows the lower active subset path for an invalid uplo selector");
        ASSERT_EQ_FLT(work[3], 231.0F, 1.0e-5F,
                      "clanhp_ preserves the invalid uplo trailing work");
        ASSERT_EQ_FLT(work[4], 232.0F, 1.0e-5F,
                      "clanhp_ preserves the final invalid uplo trailing work entry");
        ASSERT_EQ_FLT(crealf(storage[0]), 100.0F, 1.0e-5F,
                      "clanhp_ leaves the invalid uplo leading sentinel unchanged");
        ASSERT_EQ_FLT(crealf(storage[7]), 101.0F, 1.0e-5F,
                      "clanhp_ leaves the invalid uplo trailing sentinel unchanged");
    }
}

static void test_clanhp_boundary_singleton_nonunit_packed_layout(void) {
    TEST_CASE("Boundary singleton in a non-unit packed layout honors lowercase selectors and ignores the diagonal imaginary part for the max norm");
    {
        char norm = 'm';
        char uplo = 'u';
        int n = 1;
        float _Complex storage[4] = {FC(110.0F, 0.0F), FC(-6.0F, 8.0F), FC(111.0F, 0.0F), FC(112.0F, 0.0F)};
        float _Complex *ap = storage + 1;
        float work[3] = {141.0F, 241.0F, 242.0F};

        float value = clanhp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_FLT(value, 6.0F, 1.0e-5F,
                      "clanhp_ ignores the singleton diagonal imaginary part");
        ASSERT_EQ_FLT(work[0], 141.0F, 1.0e-5F,
                      "clanhp_ preserves the boundary work buffer start");
        ASSERT_EQ_FLT(work[2], 242.0F, 1.0e-5F,
                      "clanhp_ preserves the boundary work buffer end");
        ASSERT_EQ_FLT(crealf(storage[0]), 110.0F, 1.0e-5F,
                      "clanhp_ leaves the boundary leading sentinel unchanged");
        ASSERT_EQ_FLT(crealf(storage[3]), 112.0F, 1.0e-5F,
                      "clanhp_ leaves the boundary trailing sentinel unchanged");
    }
}

int main(void) {
    test_clanhp_upper_subset_nonunit_packed_layout();
    test_clanhp_lower_subset_nonunit_packed_layout();
    test_clanhp_detects_invalid_norm_nonunit_packed_layout();
    test_clanhp_detects_invalid_uplo_nonunit_packed_layout();
    test_clanhp_boundary_singleton_nonunit_packed_layout();
    print_test_summary("clanhp_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}