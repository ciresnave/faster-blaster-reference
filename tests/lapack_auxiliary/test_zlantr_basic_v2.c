/* Additional deterministic tests for zlantr_. */
#include "../test_common.h"
#include <math.h>

#define ZC(re, im) __builtin_complex((double)(re), (double)(im))

extern double zlantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n,
                      const double _Complex *a, const int *lda, double *work);

static void test_zlantr_upper_subset_nonunit_layout(void) {
    TEST_SUITE("zlantr_ v2");

    TEST_CASE("Upper subset in a non-unit stride layout uses only the active subset for the one norm");
    {
        int m = 2;
        int n = 4;
        int lda = 4;
        double work[4] = {11.0, 12.0, 13.0, 14.0};
        double _Complex a[16] = {ZC(1.0, 0.0), ZC(50.0, 0.0), ZC(91.0, 0.0), ZC(92.0, 0.0),
                                 ZC(2.0, 0.0), ZC(3.0, 0.0), ZC(93.0, 0.0), ZC(94.0, 0.0),
                                 ZC(4.0, 0.0), ZC(5.0, 0.0), ZC(95.0, 0.0), ZC(96.0, 0.0),
                                 ZC(6.0, 0.0), ZC(7.0, 0.0), ZC(97.0, 0.0), ZC(98.0, 0.0)};

        ASSERT_EQ_DBL(zlantr_("1", "U", "N", &m, &n, a, &lda, work), 13.0, 1.0e-12,
                      "zlantr_ computes the upper subset one norm in a non-unit stride layout");
        ASSERT_EQ_DBL(work[0], 11.0, 1.0e-12, "zlantr_ preserves the upper subset work buffer start");
        ASSERT_EQ_DBL(work[3], 14.0, 1.0e-12, "zlantr_ preserves the upper subset work buffer end");
    }
}

static void test_zlantr_lower_subset_nonunit_layout(void) {
    TEST_CASE("Lower subset in a non-unit stride layout uses only the active subset for the infinity norm");
    {
        int m = 4;
        int n = 2;
        int lda = 5;
        double work[4] = {21.0, 22.0, 23.0, 24.0};
        double _Complex a[10] = {ZC(1.0, 0.0), ZC(2.0, 0.0), ZC(3.0, 0.0), ZC(4.0, 0.0), ZC(90.0, 0.0),
                                 ZC(50.0, 0.0), ZC(5.0, 0.0), ZC(6.0, 0.0), ZC(7.0, 0.0), ZC(91.0, 0.0)};

        ASSERT_EQ_DBL(zlantr_("I", "L", "N", &m, &n, a, &lda, work), 11.0, 1.0e-12,
                      "zlantr_ computes the lower subset infinity norm in a non-unit stride layout");
        ASSERT_EQ_DBL(work[0], 21.0, 1.0e-12, "zlantr_ preserves the lower subset work buffer start");
        ASSERT_EQ_DBL(work[3], 24.0, 1.0e-12, "zlantr_ preserves the lower subset work buffer end");
    }
}

static void test_zlantr_detects_invalid_norm_nonunit_layout(void) {
    TEST_CASE("Detects an invalid norm selector in a non-unit stride layout by falling back to the Frobenius norm");
    {
        int m = 3;
        int n = 3;
        int lda = 5;
        double work[3] = {31.0, 32.0, 33.0};
        double _Complex a[15] = {ZC(2.0, 0.0), ZC(50.0, 0.0), ZC(51.0, 0.0), ZC(90.0, 0.0), ZC(91.0, 0.0),
                                 ZC(3.0, 0.0), ZC(4.0, 0.0), ZC(52.0, 0.0), ZC(92.0, 0.0), ZC(93.0, 0.0),
                                 ZC(5.0, 0.0), ZC(6.0, 0.0), ZC(7.0, 0.0), ZC(94.0, 0.0), ZC(95.0, 0.0)};

        ASSERT_EQ_DBL(zlantr_("Q", "U", "N", &m, &n, a, &lda, work), sqrt(139.0), 1.0e-12,
                      "zlantr_ uses the Frobenius fallback for an invalid norm selector");
        ASSERT_EQ_DBL(work[0], 31.0, 1.0e-12, "zlantr_ preserves the invalid norm work buffer start");
        ASSERT_EQ_DBL(work[2], 33.0, 1.0e-12, "zlantr_ preserves the invalid norm work buffer end");
    }
}

static void test_zlantr_detects_invalid_uplo_nonunit_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit stride layout by using the lower active subset");
    {
        int m = 4;
        int n = 2;
        int lda = 5;
        double work[4] = {41.0, 42.0, 43.0, 44.0};
        double _Complex a[10] = {ZC(1.0, 0.0), ZC(2.0, 0.0), ZC(3.0, 0.0), ZC(4.0, 0.0), ZC(90.0, 0.0),
                                 ZC(50.0, 0.0), ZC(5.0, 0.0), ZC(6.0, 0.0), ZC(7.0, 0.0), ZC(91.0, 0.0)};

        ASSERT_EQ_DBL(zlantr_("M", "X", "N", &m, &n, a, &lda, work), 7.0, 1.0e-12,
                      "zlantr_ ignores invalid upper entries and follows the lower subset path");
        ASSERT_EQ_DBL(work[0], 41.0, 1.0e-12, "zlantr_ preserves the invalid uplo work buffer start");
        ASSERT_EQ_DBL(work[3], 44.0, 1.0e-12, "zlantr_ preserves the invalid uplo work buffer end");
    }
}

int main(void) {
    srand(42);
    test_zlantr_upper_subset_nonunit_layout();
    test_zlantr_lower_subset_nonunit_layout();
    test_zlantr_detects_invalid_norm_nonunit_layout();
    test_zlantr_detects_invalid_uplo_nonunit_layout();
    print_test_summary("zlantr_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}