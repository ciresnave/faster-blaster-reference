/* Additional deterministic tests for zlantb_. */
#include "../test_common.h"
#include <math.h>

#define ZC(re, im) __builtin_complex((double)(re), (double)(im))

extern double zlantb_(char *norm, char *uplo, char *diag, int *n, int *k, double _Complex *ab, int *ldab,
                      double *rwork);

static void test_zlantb_upper_subset_nonunit_band_layout(void) {
    TEST_SUITE("zlantb_ v2");

    TEST_CASE("Upper active subset in a non-unit band layout uses only active entries for the one norm");
    {
        char norm = '1';
        char uplo = 'U';
        char diag = 'N';
        int n = 3;
        int k = 1;
        int ldab = 4;
        double _Complex ab[12] = {ZC(91.0, 0.0), ZC(1.0, 0.0), ZC(92.0, 0.0), ZC(93.0, 0.0),
                                  ZC(2.0, 0.0), ZC(3.0, 0.0), ZC(94.0, 0.0), ZC(95.0, 0.0),
                                  ZC(4.0, 0.0), ZC(5.0, 0.0), ZC(96.0, 0.0), ZC(97.0, 0.0)};
        double rwork[5] = {101.0, 102.0, 103.0, 201.0, 202.0};

        double value = zlantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, rwork);

        ASSERT_EQ_DBL(value, 9.0, 1.0e-12,
                      "zlantb_ computes the upper active subset one norm");
        ASSERT_EQ_DBL(rwork[3], 201.0, 1.0e-12,
                      "zlantb_ preserves non-unit band layout trailing work");
        ASSERT_EQ_DBL(rwork[4], 202.0, 1.0e-12,
                      "zlantb_ preserves the final upper subset trailing work entry");
    }
}

static void test_zlantb_lower_subset_nonunit_band_layout(void) {
    TEST_CASE("Lower active subset in a non-unit band layout uses only active entries for the infinity norm");
    {
        char norm = 'I';
        char uplo = 'L';
        char diag = 'N';
        int n = 3;
        int k = 1;
        int ldab = 4;
        double _Complex ab[12] = {ZC(1.0, 0.0), ZC(2.0, 0.0), ZC(91.0, 0.0), ZC(92.0, 0.0),
                                  ZC(3.0, 0.0), ZC(4.0, 0.0), ZC(93.0, 0.0), ZC(94.0, 0.0),
                                  ZC(5.0, 0.0), ZC(95.0, 0.0), ZC(96.0, 0.0), ZC(97.0, 0.0)};
        double rwork[5] = {111.0, 112.0, 113.0, 211.0, 212.0};

        double value = zlantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, rwork);

        ASSERT_EQ_DBL(value, 9.0, 1.0e-12,
                      "zlantb_ computes the lower active subset infinity norm");
        ASSERT_EQ_DBL(rwork[3], 211.0, 1.0e-12,
                      "zlantb_ preserves lower subset trailing work");
        ASSERT_EQ_DBL(rwork[4], 212.0, 1.0e-12,
                      "zlantb_ preserves the final lower subset trailing work entry");
    }
}

static void test_zlantb_detects_invalid_norm_nonunit_band_layout(void) {
    TEST_CASE("Detects an invalid norm selector in a non-unit band layout by falling back to the Frobenius norm");
    {
        char norm = 'Q';
        char uplo = 'U';
        char diag = 'N';
        int n = 3;
        int k = 1;
        int ldab = 4;
        double _Complex ab[12] = {ZC(81.0, 0.0), ZC(1.0, 0.0), ZC(82.0, 0.0), ZC(83.0, 0.0),
                                  ZC(2.0, 0.0), ZC(3.0, 0.0), ZC(84.0, 0.0), ZC(85.0, 0.0),
                                  ZC(4.0, 0.0), ZC(5.0, 0.0), ZC(86.0, 0.0), ZC(87.0, 0.0)};
        double rwork[5] = {121.0, 122.0, 123.0, 221.0, 222.0};

        double value = zlantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, rwork);

        ASSERT_EQ_DBL(value, sqrt(55.0), 1.0e-12,
                      "zlantb_ uses the Frobenius fallback for an invalid norm selector");
        ASSERT_EQ_DBL(rwork[0], 121.0, 1.0e-12,
                      "zlantb_ preserves the invalid norm work buffer start");
        ASSERT_EQ_DBL(rwork[4], 222.0, 1.0e-12,
                      "zlantb_ preserves the invalid norm work buffer end");
    }
}

static void test_zlantb_detects_invalid_uplo_nonunit_band_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit band layout by using the lower active subset");
    {
        char norm = 'I';
        char uplo = 'X';
        char diag = 'N';
        int n = 3;
        int k = 1;
        int ldab = 4;
        double _Complex ab[12] = {ZC(1.0, 0.0), ZC(2.0, 0.0), ZC(71.0, 0.0), ZC(72.0, 0.0),
                                  ZC(3.0, 0.0), ZC(4.0, 0.0), ZC(73.0, 0.0), ZC(74.0, 0.0),
                                  ZC(5.0, 0.0), ZC(75.0, 0.0), ZC(76.0, 0.0), ZC(77.0, 0.0)};
        double rwork[5] = {131.0, 132.0, 133.0, 231.0, 232.0};

        double value = zlantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, rwork);

        ASSERT_EQ_DBL(value, 9.0, 1.0e-12,
                      "zlantb_ follows the lower active subset path for an invalid uplo selector");
        ASSERT_EQ_DBL(rwork[3], 231.0, 1.0e-12,
                      "zlantb_ preserves the invalid uplo trailing work");
        ASSERT_EQ_DBL(rwork[4], 232.0, 1.0e-12,
                      "zlantb_ preserves the final invalid uplo trailing work entry");
    }
}

static void test_zlantb_detects_invalid_diag_nonunit_band_layout(void) {
    TEST_CASE("Detects an invalid diag selector in a non-unit band layout by treating the diagonal as non-unit");
    {
        char norm = 'M';
        char uplo = 'U';
        char diag = 'X';
        int n = 2;
        int k = 1;
        int ldab = 4;
        double _Complex ab[8] = {ZC(61.0, 0.0), ZC(7.0, 0.0), ZC(62.0, 0.0), ZC(63.0, 0.0),
                                 ZC(1.0, 0.0), ZC(9.0, 0.0), ZC(64.0, 0.0), ZC(65.0, 0.0)};
        double rwork[4] = {141.0, 142.0, 241.0, 242.0};

        double value = zlantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, rwork);

        ASSERT_EQ_DBL(value, 9.0, 1.0e-12,
                      "zlantb_ treats an invalid diag selector as non-unit");
        ASSERT_EQ_DBL(rwork[0], 141.0, 1.0e-12,
                      "zlantb_ preserves the invalid diag work buffer start");
        ASSERT_EQ_DBL(rwork[3], 242.0, 1.0e-12,
                      "zlantb_ preserves the invalid diag work buffer end");
    }
}

int main(void) {
    test_zlantb_upper_subset_nonunit_band_layout();
    test_zlantb_lower_subset_nonunit_band_layout();
    test_zlantb_detects_invalid_norm_nonunit_band_layout();
    test_zlantb_detects_invalid_uplo_nonunit_band_layout();
    test_zlantb_detects_invalid_diag_nonunit_band_layout();
    print_test_summary("zlantb_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}