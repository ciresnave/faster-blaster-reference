/* Additional deterministic tests for slantb_. */
#include "../test_common.h"
#include <math.h>

extern float slantb_(char *norm, char *uplo, char *diag, int *n, int *k, float *ab, int *ldab, float *work);

static void test_slantb_upper_subset_nonunit_band_layout(void) {
    TEST_SUITE("slantb_ v2");

    TEST_CASE("Upper active subset in a non-unit band layout uses only active entries for the one norm");
    {
        char norm = '1';
        char uplo = 'U';
        char diag = 'N';
        int n = 3;
        int k = 1;
        int ldab = 4;
        float ab[12] = {91.0F, 1.0F, 92.0F, 93.0F, 2.0F, 3.0F, 94.0F, 95.0F, 4.0F, 5.0F, 96.0F, 97.0F};
        float work[5] = {101.0F, 102.0F, 103.0F, 201.0F, 202.0F};

        float value = slantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, work);

        ASSERT_EQ_FLT(value, 9.0F, 1.0e-5F,
                      "slantb_ computes the upper active subset one norm");
        ASSERT_EQ_FLT(work[3], 201.0F, 1.0e-5F,
                      "slantb_ preserves non-unit band layout trailing work");
        ASSERT_EQ_FLT(work[4], 202.0F, 1.0e-5F,
                      "slantb_ preserves the final upper subset trailing work entry");
    }
}

static void test_slantb_lower_subset_nonunit_band_layout(void) {
    TEST_CASE("Lower active subset in a non-unit band layout uses only active entries for the infinity norm");
    {
        char norm = 'I';
        char uplo = 'L';
        char diag = 'N';
        int n = 3;
        int k = 1;
        int ldab = 4;
        float ab[12] = {1.0F, 2.0F, 91.0F, 92.0F, 3.0F, 4.0F, 93.0F, 94.0F, 5.0F, 95.0F, 96.0F, 97.0F};
        float work[5] = {111.0F, 112.0F, 113.0F, 211.0F, 212.0F};

        float value = slantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, work);

        ASSERT_EQ_FLT(value, 9.0F, 1.0e-5F,
                      "slantb_ computes the lower active subset infinity norm");
        ASSERT_EQ_FLT(work[3], 211.0F, 1.0e-5F,
                      "slantb_ preserves lower subset trailing work");
        ASSERT_EQ_FLT(work[4], 212.0F, 1.0e-5F,
                      "slantb_ preserves the final lower subset trailing work entry");
    }
}

static void test_slantb_detects_invalid_norm_nonunit_band_layout(void) {
    TEST_CASE("Detects an invalid norm selector in a non-unit band layout by falling back to the Frobenius norm");
    {
        char norm = 'Q';
        char uplo = 'U';
        char diag = 'N';
        int n = 3;
        int k = 1;
        int ldab = 4;
        float ab[12] = {81.0F, 1.0F, 82.0F, 83.0F, 2.0F, 3.0F, 84.0F, 85.0F, 4.0F, 5.0F, 86.0F, 87.0F};
        float work[5] = {121.0F, 122.0F, 123.0F, 221.0F, 222.0F};

        float value = slantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, work);

        ASSERT_EQ_FLT(value, sqrtf(55.0F), 1.0e-5F,
                      "slantb_ uses the Frobenius fallback for an invalid norm selector");
        ASSERT_EQ_FLT(work[0], 121.0F, 1.0e-5F,
                      "slantb_ preserves the invalid norm work buffer start");
        ASSERT_EQ_FLT(work[4], 222.0F, 1.0e-5F,
                      "slantb_ preserves the invalid norm work buffer end");
    }
}

static void test_slantb_detects_invalid_uplo_nonunit_band_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit band layout by using the lower active subset");
    {
        char norm = 'I';
        char uplo = 'X';
        char diag = 'N';
        int n = 3;
        int k = 1;
        int ldab = 4;
        float ab[12] = {1.0F, 2.0F, 71.0F, 72.0F, 3.0F, 4.0F, 73.0F, 74.0F, 5.0F, 75.0F, 76.0F, 77.0F};
        float work[5] = {131.0F, 132.0F, 133.0F, 231.0F, 232.0F};

        float value = slantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, work);

        ASSERT_EQ_FLT(value, 9.0F, 1.0e-5F,
                      "slantb_ follows the lower active subset path for an invalid uplo selector");
        ASSERT_EQ_FLT(work[3], 231.0F, 1.0e-5F,
                      "slantb_ preserves the invalid uplo trailing work");
        ASSERT_EQ_FLT(work[4], 232.0F, 1.0e-5F,
                      "slantb_ preserves the final invalid uplo trailing work entry");
    }
}

static void test_slantb_detects_invalid_diag_nonunit_band_layout(void) {
    TEST_CASE("Detects an invalid diag selector in a non-unit band layout by treating the diagonal as non-unit");
    {
        char norm = 'M';
        char uplo = 'U';
        char diag = 'X';
        int n = 2;
        int k = 1;
        int ldab = 4;
        float ab[8] = {61.0F, 7.0F, 62.0F, 63.0F, 1.0F, 9.0F, 64.0F, 65.0F};
        float work[4] = {141.0F, 142.0F, 241.0F, 242.0F};

        float value = slantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, work);

        ASSERT_EQ_FLT(value, 9.0F, 1.0e-5F,
                      "slantb_ treats an invalid diag selector as non-unit");
        ASSERT_EQ_FLT(work[0], 141.0F, 1.0e-5F,
                      "slantb_ preserves the invalid diag work buffer start");
        ASSERT_EQ_FLT(work[3], 242.0F, 1.0e-5F,
                      "slantb_ preserves the invalid diag work buffer end");
    }
}

int main(void) {
    test_slantb_upper_subset_nonunit_band_layout();
    test_slantb_lower_subset_nonunit_band_layout();
    test_slantb_detects_invalid_norm_nonunit_band_layout();
    test_slantb_detects_invalid_uplo_nonunit_band_layout();
    test_slantb_detects_invalid_diag_nonunit_band_layout();
    print_test_summary("slantb_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}