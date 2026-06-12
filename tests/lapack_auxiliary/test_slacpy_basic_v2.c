/* Additional deterministic tests for slacpy_. */
#include "../test_common.h"

extern void slacpy_(const char *uplo, const int *m, const int *n, const float *a, const int *lda, float *b,
                    const int *ldb);

static float expected_slacpy_value(int row, int col) {
    return (100.0F * (float)(col + 1)) + (float)(row + 1);
}

static void fill_slacpy_source(float *matrix, int lda, int n) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < lda; ++row) {
            matrix[row + (col * lda)] = expected_slacpy_value(row, col);
        }
    }
}

static void fill_slacpy_dest(float *matrix, int size, float value) {
    for (int index = 0; index < size; ++index) {
        matrix[index] = value;
    }
}

static void test_slacpy_upper_subset_nonunit_layout(void) {
    TEST_SUITE("slacpy_ v2");

    TEST_CASE("Upper subset in a non-unit stride layout copies only active entries");
    {
        char uplo = 'U';
        int m = 3;
        int n = 4;
        int lda = 5;
        int ldb = 6;
        float a[20];
        float b[24];

        fill_slacpy_source(a, lda, n);
        fill_slacpy_dest(b, 24, -9.0F);

        slacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_FLT(b[0], expected_slacpy_value(0, 0), 1.0e-6F, "slacpy_ copies the upper subset diagonal entry");
        ASSERT_EQ_FLT(b[6], expected_slacpy_value(0, 1), 1.0e-6F, "slacpy_ copies the first upper subset off-diagonal entry");
        ASSERT_EQ_FLT(b[13], expected_slacpy_value(1, 2), 1.0e-6F, "slacpy_ copies the second upper subset off-diagonal entry");
        ASSERT_EQ_FLT(b[20], expected_slacpy_value(2, 3), 1.0e-6F, "slacpy_ copies the final upper subset off-diagonal entry");
        ASSERT_EQ_FLT(b[1], -9.0F, 1.0e-6F, "slacpy_ preserves lower subset entries in upper mode");
        ASSERT_EQ_FLT(b[3], -9.0F, 1.0e-6F, "slacpy_ preserves upper subset padding rows");
        ASSERT_EQ_FLT(b[23], -9.0F, 1.0e-6F, "slacpy_ preserves the final upper subset padding entry");
    }
}

static void test_slacpy_lower_subset_nonunit_layout(void) {
    TEST_CASE("Lower subset in a non-unit stride layout copies only active entries");
    {
        char uplo = 'L';
        int m = 4;
        int n = 3;
        int lda = 6;
        int ldb = 6;
        float a[18];
        float b[18];

        fill_slacpy_source(a, lda, n);
        fill_slacpy_dest(b, 18, -7.0F);

        slacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_FLT(b[0], expected_slacpy_value(0, 0), 1.0e-6F, "slacpy_ copies the lower subset diagonal entry");
        ASSERT_EQ_FLT(b[1], expected_slacpy_value(1, 0), 1.0e-6F, "slacpy_ copies the first lower subset off-diagonal entry");
        ASSERT_EQ_FLT(b[3], expected_slacpy_value(3, 0), 1.0e-6F, "slacpy_ copies the tall lower subset entry");
        ASSERT_EQ_FLT(b[15], expected_slacpy_value(3, 2), 1.0e-6F, "slacpy_ copies the final lower subset off-diagonal entry");
        ASSERT_EQ_FLT(b[6], -7.0F, 1.0e-6F, "slacpy_ preserves upper subset entries in lower mode");
        ASSERT_EQ_FLT(b[4], -7.0F, 1.0e-6F, "slacpy_ preserves lower subset padding rows");
        ASSERT_EQ_FLT(b[17], -7.0F, 1.0e-6F, "slacpy_ preserves the final lower subset padding entry");
    }
}

static void test_slacpy_detects_invalid_uplo_nonunit_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit stride layout by copying the full active subset");
    {
        char uplo = 'X';
        int m = 3;
        int n = 4;
        int lda = 5;
        int ldb = 6;
        float a[20];
        float b[24];

        fill_slacpy_source(a, lda, n);
        fill_slacpy_dest(b, 24, -5.0F);

        slacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_FLT(b[0], expected_slacpy_value(0, 0), 1.0e-6F, "slacpy_ copies the invalid full subset diagonal entry");
        ASSERT_EQ_FLT(b[1], expected_slacpy_value(1, 0), 1.0e-6F, "slacpy_ copies the invalid full subset lower entry");
        ASSERT_EQ_FLT(b[6], expected_slacpy_value(0, 1), 1.0e-6F, "slacpy_ copies the invalid full subset upper entry");
        ASSERT_EQ_FLT(b[20], expected_slacpy_value(2, 3), 1.0e-6F, "slacpy_ copies the final invalid full subset entry");
        ASSERT_EQ_FLT(b[3], -5.0F, 1.0e-6F, "slacpy_ preserves invalid subset padding rows");
        ASSERT_EQ_FLT(b[23], -5.0F, 1.0e-6F, "slacpy_ preserves the final invalid subset padding entry");
    }
}

static void test_slacpy_lowercase_upper_subset_nonunit_layout(void) {
    TEST_CASE("Lowercase u copies the upper active subset in a non-unit stride layout");
    {
        char uplo = 'u';
        int m = 2;
        int n = 4;
        int lda = 4;
        int ldb = 5;
        float a[16];
        float b[20];

        fill_slacpy_source(a, lda, n);
        fill_slacpy_dest(b, 20, -3.0F);

        slacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_FLT(b[0], expected_slacpy_value(0, 0), 1.0e-6F, "slacpy_ copies the lowercase upper subset diagonal entry");
        ASSERT_EQ_FLT(b[5], expected_slacpy_value(0, 1), 1.0e-6F, "slacpy_ copies the lowercase upper subset off-diagonal entry");
        ASSERT_EQ_FLT(b[16], expected_slacpy_value(1, 3), 1.0e-6F, "slacpy_ copies the trailing lowercase upper subset entry");
        ASSERT_EQ_FLT(b[1], -3.0F, 1.0e-6F, "slacpy_ preserves lowercase upper subset lower entries");
        ASSERT_EQ_FLT(b[2], -3.0F, 1.0e-6F, "slacpy_ preserves lowercase upper subset padding rows");
        ASSERT_EQ_FLT(b[19], -3.0F, 1.0e-6F, "slacpy_ preserves the final lowercase upper subset padding entry");
    }
}

int main(void) {
    srand(42);
    test_slacpy_upper_subset_nonunit_layout();
    test_slacpy_lower_subset_nonunit_layout();
    test_slacpy_detects_invalid_uplo_nonunit_layout();
    test_slacpy_lowercase_upper_subset_nonunit_layout();
    print_test_summary("slacpy_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}