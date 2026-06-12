/* Additional deterministic tests for zlanhe_. */
#include "../test_common.h"

#define ZC(re, im) __builtin_complex((double)(re), (double)(im))

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern double zlanhe_(char *norm, char *uplo, int *n, double _Complex *a, int *lda, double *work);

static void test_zlanhe_upper_subset_nonunit_leading_dimension_layout(void) {
    TEST_SUITE("zlanhe_ v2");

    TEST_CASE("Upper active subset in a non-unit leading-dimension layout uses only active entries for the one norm");
    {
        char norm = '1';
        char uplo = 'U';
        int n = 3;
        int lda = 5;
        double _Complex a[15] = {ZC(1.0, 71.0), ZC(81.0, 0.0), ZC(82.0, 0.0), ZC(83.0, 0.0),
                                 ZC(84.0, 0.0), ZC(2.0, 0.0), ZC(3.0, 72.0), ZC(85.0, 0.0),
                                 ZC(86.0, 0.0), ZC(87.0, 0.0), ZC(-4.0, 0.0), ZC(0.0, 1.0),
                                 ZC(4.0, 73.0), ZC(88.0, 0.0), ZC(89.0, 0.0)};
        double work[5] = {101.0, 102.0, 103.0, 201.0, 202.0};

        double value = zlanhe_(&norm, &uplo, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, 9.0, 1.0e-12,
                      "zlanhe_ computes the upper active subset one norm");
        ASSERT_EQ_DBL(work[3], 201.0, 1.0e-12,
                      "zlanhe_ preserves non-unit leading-dimension trailing work");
        ASSERT_EQ_DBL(work[4], 202.0, 1.0e-12,
                      "zlanhe_ preserves the final upper subset trailing work entry");
        ASSERT_EQ_DBL(creal(a[7]), 85.0, 1.0e-12,
                      "zlanhe_ leaves ignored upper-layout lower-triangle storage unchanged");
    }
}

static void test_zlanhe_lower_subset_nonunit_leading_dimension_layout(void) {
    TEST_CASE("Lower active subset in a non-unit leading-dimension layout uses only active entries for the infinity norm");
    {
        char norm = 'I';
        char uplo = 'L';
        int n = 3;
        int lda = 5;
        double _Complex a[15] = {ZC(1.0, 71.0), ZC(2.0, 0.0), ZC(-4.0, 0.0), ZC(81.0, 0.0),
                                 ZC(82.0, 0.0), ZC(91.0, 0.0), ZC(3.0, 72.0), ZC(0.0, 1.0),
                                 ZC(83.0, 0.0), ZC(84.0, 0.0), ZC(92.0, 0.0), ZC(93.0, 0.0),
                                 ZC(4.0, 73.0), ZC(85.0, 0.0), ZC(86.0, 0.0)};
        double work[5] = {111.0, 112.0, 113.0, 211.0, 212.0};

        double value = zlanhe_(&norm, &uplo, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, 9.0, 1.0e-12,
                      "zlanhe_ computes the lower active subset infinity norm");
        ASSERT_EQ_DBL(work[3], 211.0, 1.0e-12,
                      "zlanhe_ preserves lower subset trailing work");
        ASSERT_EQ_DBL(work[4], 212.0, 1.0e-12,
                      "zlanhe_ preserves the final lower subset trailing work entry");
        ASSERT_EQ_DBL(creal(a[5]), 91.0, 1.0e-12,
                      "zlanhe_ leaves ignored lower-layout upper-triangle storage unchanged");
    }
}

static void test_zlanhe_detects_invalid_norm_nonunit_leading_dimension_layout(void) {
    TEST_CASE("Detects an invalid norm selector in a non-unit leading-dimension layout by returning zero");
    {
        char norm = 'Q';
        char uplo = 'U';
        int n = 3;
        int lda = 5;
        double _Complex a[15] = {ZC(1.0, 61.0), ZC(71.0, 0.0), ZC(72.0, 0.0), ZC(73.0, 0.0),
                                 ZC(74.0, 0.0), ZC(2.0, 0.0), ZC(3.0, 62.0), ZC(75.0, 0.0),
                                 ZC(76.0, 0.0), ZC(77.0, 0.0), ZC(-4.0, 0.0), ZC(0.0, 1.0),
                                 ZC(4.0, 63.0), ZC(78.0, 0.0), ZC(79.0, 0.0)};
        double work[5] = {121.0, 122.0, 123.0, 221.0, 222.0};

        double value = zlanhe_(&norm, &uplo, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, 0.0, 1.0e-12,
                      "zlanhe_ returns zero for an invalid norm selector");
        ASSERT_EQ_DBL(work[0], 121.0, 1.0e-12,
                      "zlanhe_ preserves the invalid norm work buffer start");
        ASSERT_EQ_DBL(work[4], 222.0, 1.0e-12,
                      "zlanhe_ preserves the invalid norm work buffer end");
        ASSERT_EQ_DBL(creal(a[7]), 75.0, 1.0e-12,
                      "zlanhe_ leaves invalid norm ignored storage unchanged");
    }
}

static void test_zlanhe_detects_invalid_uplo_nonunit_leading_dimension_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit leading-dimension layout by using the lower active subset");
    {
        char norm = 'O';
        char uplo = 'X';
        int n = 3;
        int lda = 5;
        double _Complex a[15] = {ZC(1.0, 71.0), ZC(2.0, 0.0), ZC(-4.0, 0.0), ZC(81.0, 0.0),
                                 ZC(82.0, 0.0), ZC(91.0, 0.0), ZC(3.0, 72.0), ZC(0.0, 1.0),
                                 ZC(83.0, 0.0), ZC(84.0, 0.0), ZC(92.0, 0.0), ZC(93.0, 0.0),
                                 ZC(4.0, 73.0), ZC(85.0, 0.0), ZC(86.0, 0.0)};
        double work[5] = {131.0, 132.0, 133.0, 231.0, 232.0};

        double value = zlanhe_(&norm, &uplo, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, 9.0, 1.0e-12,
                      "zlanhe_ follows the lower active subset path for an invalid uplo selector");
        ASSERT_EQ_DBL(work[3], 231.0, 1.0e-12,
                      "zlanhe_ preserves the invalid uplo trailing work");
        ASSERT_EQ_DBL(work[4], 232.0, 1.0e-12,
                      "zlanhe_ preserves the final invalid uplo trailing work entry");
        ASSERT_EQ_DBL(creal(a[5]), 91.0, 1.0e-12,
                      "zlanhe_ leaves invalid uplo ignored storage unchanged");
    }
}

static void test_zlanhe_boundary_singleton_nonunit_leading_dimension_layout(void) {
    TEST_CASE("Boundary singleton in a non-unit leading-dimension layout honors lowercase selectors and ignores the diagonal imaginary part for the max norm");
    {
        char norm = 'm';
        char uplo = 'u';
        int n = 1;
        int lda = 3;
        double _Complex a[3] = {ZC(-6.0, 8.0), ZC(91.0, 0.0), ZC(92.0, 0.0)};
        double work[3] = {141.0, 241.0, 242.0};

        double value = zlanhe_(&norm, &uplo, &n, a, &lda, work);

        ASSERT_EQ_DBL(value, 6.0, 1.0e-12,
                      "zlanhe_ ignores the singleton diagonal imaginary part");
        ASSERT_EQ_DBL(work[0], 141.0, 1.0e-12,
                      "zlanhe_ preserves the boundary work buffer start");
        ASSERT_EQ_DBL(work[2], 242.0, 1.0e-12,
                      "zlanhe_ preserves the boundary work buffer end");
        ASSERT_EQ_DBL(creal(a[1]), 91.0, 1.0e-12,
                      "zlanhe_ leaves boundary padding unchanged");
    }
}

int main(void) {
    test_zlanhe_upper_subset_nonunit_leading_dimension_layout();
    test_zlanhe_lower_subset_nonunit_leading_dimension_layout();
    test_zlanhe_detects_invalid_norm_nonunit_leading_dimension_layout();
    test_zlanhe_detects_invalid_uplo_nonunit_leading_dimension_layout();
    test_zlanhe_boundary_singleton_nonunit_leading_dimension_layout();
    print_test_summary("zlanhe_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}