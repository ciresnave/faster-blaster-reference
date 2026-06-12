/* Additional deterministic tests for zlanhp_. */
#include "../test_common.h"

#define ZC(re, im) __builtin_complex((double)(re), (double)(im))

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern double zlanhp_(char *norm, char *uplo, int *n, double _Complex *ap, double *work);

static void test_zlanhp_upper_subset_nonunit_packed_layout(void) {
    TEST_SUITE("zlanhp_ v2");

    TEST_CASE("Upper active subset in a non-unit packed layout uses only active entries for the one norm");
    {
        char norm = '1';
        char uplo = 'U';
        int n = 3;
        double _Complex storage[8] = {ZC(70.0, 0.0), ZC(1.0, 71.0), ZC(2.0, 0.0), ZC(3.0, 72.0),
                                      ZC(-4.0, 0.0), ZC(0.0, 1.0), ZC(4.0, 73.0), ZC(71.0, 0.0)};
        double _Complex *ap = storage + 1;
        double work[5] = {101.0, 102.0, 103.0, 201.0, 202.0};

        double value = zlanhp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_DBL(value, 9.0, 1.0e-12,
                      "zlanhp_ computes the upper active subset one norm");
        ASSERT_EQ_DBL(work[3], 201.0, 1.0e-12,
                      "zlanhp_ preserves non-unit packed trailing work");
        ASSERT_EQ_DBL(work[4], 202.0, 1.0e-12,
                      "zlanhp_ preserves the final upper subset trailing work entry");
        ASSERT_EQ_DBL(creal(storage[0]), 70.0, 1.0e-12,
                      "zlanhp_ leaves the leading packed sentinel unchanged");
        ASSERT_EQ_DBL(creal(storage[7]), 71.0, 1.0e-12,
                      "zlanhp_ leaves the trailing packed sentinel unchanged");
    }
}

static void test_zlanhp_lower_subset_nonunit_packed_layout(void) {
    TEST_CASE("Lower active subset in a non-unit packed layout uses only active entries for the infinity norm");
    {
        char norm = 'I';
        char uplo = 'L';
        int n = 3;
        double _Complex storage[8] = {ZC(80.0, 0.0), ZC(1.0, 71.0), ZC(2.0, 0.0), ZC(-4.0, 0.0),
                                      ZC(3.0, 72.0), ZC(0.0, 1.0), ZC(4.0, 73.0), ZC(81.0, 0.0)};
        double _Complex *ap = storage + 1;
        double work[5] = {111.0, 112.0, 113.0, 211.0, 212.0};

        double value = zlanhp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_DBL(value, 9.0, 1.0e-12,
                      "zlanhp_ computes the lower active subset infinity norm");
        ASSERT_EQ_DBL(work[3], 211.0, 1.0e-12,
                      "zlanhp_ preserves lower subset trailing work");
        ASSERT_EQ_DBL(work[4], 212.0, 1.0e-12,
                      "zlanhp_ preserves the final lower subset trailing work entry");
        ASSERT_EQ_DBL(creal(storage[0]), 80.0, 1.0e-12,
                      "zlanhp_ leaves the lower packed leading sentinel unchanged");
        ASSERT_EQ_DBL(creal(storage[7]), 81.0, 1.0e-12,
                      "zlanhp_ leaves the lower packed trailing sentinel unchanged");
    }
}

static void test_zlanhp_detects_invalid_norm_nonunit_packed_layout(void) {
    TEST_CASE("Detects an invalid norm selector in a non-unit packed layout by returning zero");
    {
        char norm = 'Q';
        char uplo = 'U';
        int n = 3;
        double _Complex storage[8] = {ZC(90.0, 0.0), ZC(1.0, 61.0), ZC(2.0, 0.0), ZC(3.0, 62.0),
                                      ZC(-4.0, 0.0), ZC(0.0, 1.0), ZC(4.0, 63.0), ZC(91.0, 0.0)};
        double _Complex *ap = storage + 1;
        double work[5] = {121.0, 122.0, 123.0, 221.0, 222.0};

        double value = zlanhp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_DBL(value, 0.0, 1.0e-12,
                      "zlanhp_ returns zero for an invalid norm selector");
        ASSERT_EQ_DBL(work[0], 121.0, 1.0e-12,
                      "zlanhp_ preserves the invalid norm work buffer start");
        ASSERT_EQ_DBL(work[4], 222.0, 1.0e-12,
                      "zlanhp_ preserves the invalid norm work buffer end");
        ASSERT_EQ_DBL(creal(storage[0]), 90.0, 1.0e-12,
                      "zlanhp_ leaves the invalid norm leading sentinel unchanged");
        ASSERT_EQ_DBL(creal(storage[7]), 91.0, 1.0e-12,
                      "zlanhp_ leaves the invalid norm trailing sentinel unchanged");
    }
}

static void test_zlanhp_detects_invalid_uplo_nonunit_packed_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit packed layout by using the lower active subset");
    {
        char norm = 'O';
        char uplo = 'X';
        int n = 3;
        double _Complex storage[8] = {ZC(100.0, 0.0), ZC(1.0, 71.0), ZC(2.0, 0.0), ZC(-4.0, 0.0),
                                      ZC(3.0, 72.0), ZC(0.0, 1.0), ZC(4.0, 73.0), ZC(101.0, 0.0)};
        double _Complex *ap = storage + 1;
        double work[5] = {131.0, 132.0, 133.0, 231.0, 232.0};

        double value = zlanhp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_DBL(value, 9.0, 1.0e-12,
                      "zlanhp_ follows the lower active subset path for an invalid uplo selector");
        ASSERT_EQ_DBL(work[3], 231.0, 1.0e-12,
                      "zlanhp_ preserves the invalid uplo trailing work");
        ASSERT_EQ_DBL(work[4], 232.0, 1.0e-12,
                      "zlanhp_ preserves the final invalid uplo trailing work entry");
        ASSERT_EQ_DBL(creal(storage[0]), 100.0, 1.0e-12,
                      "zlanhp_ leaves the invalid uplo leading sentinel unchanged");
        ASSERT_EQ_DBL(creal(storage[7]), 101.0, 1.0e-12,
                      "zlanhp_ leaves the invalid uplo trailing sentinel unchanged");
    }
}

static void test_zlanhp_boundary_singleton_nonunit_packed_layout(void) {
    TEST_CASE("Boundary singleton in a non-unit packed layout honors lowercase selectors and ignores the diagonal imaginary part for the max norm");
    {
        char norm = 'm';
        char uplo = 'u';
        int n = 1;
        double _Complex storage[4] = {ZC(110.0, 0.0), ZC(-6.0, 8.0), ZC(111.0, 0.0), ZC(112.0, 0.0)};
        double _Complex *ap = storage + 1;
        double work[3] = {141.0, 241.0, 242.0};

        double value = zlanhp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_DBL(value, 6.0, 1.0e-12,
                      "zlanhp_ ignores the singleton diagonal imaginary part");
        ASSERT_EQ_DBL(work[0], 141.0, 1.0e-12,
                      "zlanhp_ preserves the boundary work buffer start");
        ASSERT_EQ_DBL(work[2], 242.0, 1.0e-12,
                      "zlanhp_ preserves the boundary work buffer end");
        ASSERT_EQ_DBL(creal(storage[0]), 110.0, 1.0e-12,
                      "zlanhp_ leaves the boundary leading sentinel unchanged");
        ASSERT_EQ_DBL(creal(storage[3]), 112.0, 1.0e-12,
                      "zlanhp_ leaves the boundary trailing sentinel unchanged");
    }
}

int main(void) {
    test_zlanhp_upper_subset_nonunit_packed_layout();
    test_zlanhp_lower_subset_nonunit_packed_layout();
    test_zlanhp_detects_invalid_norm_nonunit_packed_layout();
    test_zlanhp_detects_invalid_uplo_nonunit_packed_layout();
    test_zlanhp_boundary_singleton_nonunit_packed_layout();
    print_test_summary("zlanhp_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}