/* Additional deterministic tests for zlansp_. */
#include "../test_common.h"
#include <math.h>

#define ZC(re, im) __builtin_complex((double)(re), (double)(im))

extern double zlansp_(char *norm, char *uplo, int *n, double _Complex *ap, double *work);

static void test_zlansp_upper_subset_nonunit_packed_layout(void) {
    TEST_SUITE("zlansp_ v2");

    TEST_CASE("Upper active subset in a non-unit packed layout uses only active entries for the one norm");
    {
        char norm = '1';
        char uplo = 'U';
        int n = 3;
        double _Complex ap[6] = {ZC(1.0, 0.0), ZC(2.0, 0.0), ZC(3.0, 0.0),
                                 ZC(4.0, 0.0), ZC(5.0, 0.0), ZC(6.0, 0.0)};
        double work[5] = {101.0, 102.0, 103.0, 201.0, 202.0};

        double value = zlansp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_DBL(value, 15.0, 1.0e-12,
                      "zlansp_ computes the upper active subset one norm");
        ASSERT_EQ_DBL(work[3], 201.0, 1.0e-12,
                      "zlansp_ preserves non-unit packed layout trailing work");
        ASSERT_EQ_DBL(work[4], 202.0, 1.0e-12,
                      "zlansp_ preserves the final upper subset trailing work entry");
    }
}

static void test_zlansp_lower_subset_nonunit_packed_layout(void) {
    TEST_CASE("Lower active subset in a non-unit packed layout uses only active entries for the infinity norm");
    {
        char norm = 'I';
        char uplo = 'L';
        int n = 3;
        double _Complex ap[6] = {ZC(1.0, 0.0), ZC(2.0, 0.0), ZC(3.0, 0.0),
                                 ZC(4.0, 0.0), ZC(5.0, 0.0), ZC(6.0, 0.0)};
        double work[5] = {111.0, 112.0, 113.0, 211.0, 212.0};

        double value = zlansp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_DBL(value, 14.0, 1.0e-12,
                      "zlansp_ computes the lower active subset infinity norm");
        ASSERT_EQ_DBL(work[3], 211.0, 1.0e-12,
                      "zlansp_ preserves lower subset trailing work");
        ASSERT_EQ_DBL(work[4], 212.0, 1.0e-12,
                      "zlansp_ preserves the final lower subset trailing work entry");
    }
}

static void test_zlansp_detects_invalid_norm_nonunit_packed_layout(void) {
    TEST_CASE("Detects an invalid norm selector in a non-unit packed layout by falling back to the Frobenius norm");
    {
        char norm = 'Q';
        char uplo = 'U';
        int n = 3;
        double _Complex ap[6] = {ZC(2.0, 0.0), ZC(3.0, 0.0), ZC(4.0, 0.0),
                                 ZC(5.0, 0.0), ZC(6.0, 0.0), ZC(7.0, 0.0)};
        double work[5] = {121.0, 122.0, 123.0, 221.0, 222.0};

        double value = zlansp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_DBL(value, sqrt(209.0), 1.0e-12,
                      "zlansp_ uses the Frobenius fallback for an invalid norm selector");
        ASSERT_EQ_DBL(work[0], 121.0, 1.0e-12,
                      "zlansp_ preserves the invalid norm work buffer start");
        ASSERT_EQ_DBL(work[4], 222.0, 1.0e-12,
                      "zlansp_ preserves the invalid norm work buffer end");
    }
}

static void test_zlansp_detects_invalid_uplo_nonunit_packed_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit packed layout by using the lower active subset");
    {
        char norm = 'O';
        char uplo = 'X';
        int n = 3;
        double _Complex ap[6] = {ZC(1.0, 0.0), ZC(2.0, 0.0), ZC(3.0, 0.0),
                                 ZC(4.0, 0.0), ZC(5.0, 0.0), ZC(6.0, 0.0)};
        double work[5] = {131.0, 132.0, 133.0, 231.0, 232.0};

        double value = zlansp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_DBL(value, 14.0, 1.0e-12,
                      "zlansp_ follows the lower active subset path for an invalid uplo selector");
        ASSERT_EQ_DBL(work[3], 231.0, 1.0e-12,
                      "zlansp_ preserves the invalid uplo trailing work");
        ASSERT_EQ_DBL(work[4], 232.0, 1.0e-12,
                      "zlansp_ preserves the final invalid uplo trailing work entry");
    }
}

static void test_zlansp_lowercase_selectors_nonunit_packed_layout(void) {
    TEST_CASE("Lowercase selectors in a non-unit packed layout compute the upper active subset max norm");
    {
        char norm = 'm';
        char uplo = 'u';
        int n = 2;
        double _Complex ap[3] = {ZC(1.0, 0.0), ZC(-4.0, 0.0), ZC(2.0, 0.0)};
        double work[4] = {141.0, 142.0, 241.0, 242.0};

        double value = zlansp_(&norm, &uplo, &n, ap, work);

        ASSERT_EQ_DBL(value, 4.0, 1.0e-12,
                      "zlansp_ honors lowercase selectors for the upper active subset max norm");
        ASSERT_EQ_DBL(work[0], 141.0, 1.0e-12,
                      "zlansp_ preserves the lowercase selector work buffer start");
        ASSERT_EQ_DBL(work[3], 242.0, 1.0e-12,
                      "zlansp_ preserves the lowercase selector work buffer end");
    }
}

int main(void) {
    test_zlansp_upper_subset_nonunit_packed_layout();
    test_zlansp_lower_subset_nonunit_packed_layout();
    test_zlansp_detects_invalid_norm_nonunit_packed_layout();
    test_zlansp_detects_invalid_uplo_nonunit_packed_layout();
    test_zlansp_lowercase_selectors_nonunit_packed_layout();
    print_test_summary("zlansp_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}