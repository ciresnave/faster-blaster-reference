/* Additional deterministic tests for dlantb_. */
#include "../test_common.h"
#include <math.h>

extern double dlantb_(char *norm, char *uplo, char *diag, int *n, int *k, double *ab, int *ldab, double *work);

static void test_dlantb_upper_subset_nonunit_band_layout(void) {
    TEST_SUITE("dlantb_ v2");

    TEST_CASE("Upper active subset in a non-unit band layout uses only active entries for the one norm");
    {
        char norm = '1';
        char uplo = 'U';
        char diag = 'N';
        int n = 3;
        int k = 1;
        int ldab = 4;
        double ab[12] = {91.0, 1.0, 92.0, 93.0, 2.0, 3.0, 94.0, 95.0, 4.0, 5.0, 96.0, 97.0};
        double work[5] = {101.0, 102.0, 103.0, 201.0, 202.0};

        double value = dlantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, work);

        ASSERT_EQ_DBL(value, 9.0, 1.0e-12,
                      "dlantb_ computes the upper active subset one norm");
        ASSERT_EQ_DBL(work[3], 201.0, 1.0e-12,
                      "dlantb_ preserves non-unit band layout trailing work");
        ASSERT_EQ_DBL(work[4], 202.0, 1.0e-12,
                      "dlantb_ preserves the final upper subset trailing work entry");
    }
}

static void test_dlantb_lower_subset_nonunit_band_layout(void) {
    TEST_CASE("Lower active subset in a non-unit band layout uses only active entries for the infinity norm");
    {
        char norm = 'I';
        char uplo = 'L';
        char diag = 'N';
        int n = 3;
        int k = 1;
        int ldab = 4;
        double ab[12] = {1.0, 2.0, 91.0, 92.0, 3.0, 4.0, 93.0, 94.0, 5.0, 95.0, 96.0, 97.0};
        double work[5] = {111.0, 112.0, 113.0, 211.0, 212.0};

        double value = dlantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, work);

        ASSERT_EQ_DBL(value, 9.0, 1.0e-12,
                      "dlantb_ computes the lower active subset infinity norm");
        ASSERT_EQ_DBL(work[3], 211.0, 1.0e-12,
                      "dlantb_ preserves lower subset trailing work");
        ASSERT_EQ_DBL(work[4], 212.0, 1.0e-12,
                      "dlantb_ preserves the final lower subset trailing work entry");
    }
}

static void test_dlantb_detects_invalid_norm_nonunit_band_layout(void) {
    TEST_CASE("Detects an invalid norm selector in a non-unit band layout by falling back to the Frobenius norm");
    {
        char norm = 'Q';
        char uplo = 'U';
        char diag = 'N';
        int n = 3;
        int k = 1;
        int ldab = 4;
        double ab[12] = {81.0, 1.0, 82.0, 83.0, 2.0, 3.0, 84.0, 85.0, 4.0, 5.0, 86.0, 87.0};
        double work[5] = {121.0, 122.0, 123.0, 221.0, 222.0};

        double value = dlantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, work);

        ASSERT_EQ_DBL(value, sqrt(55.0), 1.0e-12,
                      "dlantb_ uses the Frobenius fallback for an invalid norm selector");
        ASSERT_EQ_DBL(work[0], 121.0, 1.0e-12,
                      "dlantb_ preserves the invalid norm work buffer start");
        ASSERT_EQ_DBL(work[4], 222.0, 1.0e-12,
                      "dlantb_ preserves the invalid norm work buffer end");
    }
}

static void test_dlantb_detects_invalid_uplo_nonunit_band_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit band layout by using the lower active subset");
    {
        char norm = 'I';
        char uplo = 'X';
        char diag = 'N';
        int n = 3;
        int k = 1;
        int ldab = 4;
        double ab[12] = {1.0, 2.0, 71.0, 72.0, 3.0, 4.0, 73.0, 74.0, 5.0, 75.0, 76.0, 77.0};
        double work[5] = {131.0, 132.0, 133.0, 231.0, 232.0};

        double value = dlantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, work);

        ASSERT_EQ_DBL(value, 9.0, 1.0e-12,
                      "dlantb_ follows the lower active subset path for an invalid uplo selector");
        ASSERT_EQ_DBL(work[3], 231.0, 1.0e-12,
                      "dlantb_ preserves the invalid uplo trailing work");
        ASSERT_EQ_DBL(work[4], 232.0, 1.0e-12,
                      "dlantb_ preserves the final invalid uplo trailing work entry");
    }
}

static void test_dlantb_detects_invalid_diag_nonunit_band_layout(void) {
    TEST_CASE("Detects an invalid diag selector in a non-unit band layout by treating the diagonal as non-unit");
    {
        char norm = 'M';
        char uplo = 'U';
        char diag = 'X';
        int n = 2;
        int k = 1;
        int ldab = 4;
        double ab[8] = {61.0, 7.0, 62.0, 63.0, 1.0, 9.0, 64.0, 65.0};
        double work[4] = {141.0, 142.0, 241.0, 242.0};

        double value = dlantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, work);

        ASSERT_EQ_DBL(value, 9.0, 1.0e-12,
                      "dlantb_ treats an invalid diag selector as non-unit");
        ASSERT_EQ_DBL(work[0], 141.0, 1.0e-12,
                      "dlantb_ preserves the invalid diag work buffer start");
        ASSERT_EQ_DBL(work[3], 242.0, 1.0e-12,
                      "dlantb_ preserves the invalid diag work buffer end");
    }
}

int main(void) {
    test_dlantb_upper_subset_nonunit_band_layout();
    test_dlantb_lower_subset_nonunit_band_layout();
    test_dlantb_detects_invalid_norm_nonunit_band_layout();
    test_dlantb_detects_invalid_uplo_nonunit_band_layout();
    test_dlantb_detects_invalid_diag_nonunit_band_layout();
    print_test_summary("dlantb_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}