/* Additional deterministic tests for dlacpy_. */
#include "../test_common.h"

extern void dlacpy_(const char *uplo, const int *m, const int *n, const double *a, const int *lda, double *b,
                    const int *ldb);

static double expected_dlacpy_value(int row, int col) {
    return (100.0 * (double)(col + 1)) + (double)(row + 1);
}

static void fill_dlacpy_source(double *matrix, int lda, int n) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < lda; ++row) {
            matrix[row + (col * lda)] = expected_dlacpy_value(row, col);
        }
    }
}

static void fill_dlacpy_dest(double *matrix, int size, double value) {
    for (int index = 0; index < size; ++index) {
        matrix[index] = value;
    }
}

static void test_dlacpy_upper_subset_nonunit_layout(void) {
    TEST_SUITE("dlacpy_ v2");

    TEST_CASE("Upper subset in a non-unit stride layout copies only active entries");
    {
        char uplo = 'U';
        int m = 3;
        int n = 4;
        int lda = 5;
        int ldb = 6;
        double a[20];
        double b[24];

        fill_dlacpy_source(a, lda, n);
        fill_dlacpy_dest(b, 24, -9.0);

        dlacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(b[0], expected_dlacpy_value(0, 0), 1.0e-12, "dlacpy_ copies the upper subset diagonal entry");
        ASSERT_EQ_DBL(b[6], expected_dlacpy_value(0, 1), 1.0e-12, "dlacpy_ copies the first upper subset off-diagonal entry");
        ASSERT_EQ_DBL(b[13], expected_dlacpy_value(1, 2), 1.0e-12, "dlacpy_ copies the second upper subset off-diagonal entry");
        ASSERT_EQ_DBL(b[20], expected_dlacpy_value(2, 3), 1.0e-12, "dlacpy_ copies the final upper subset off-diagonal entry");
        ASSERT_EQ_DBL(b[1], -9.0, 1.0e-12, "dlacpy_ preserves lower subset entries in upper mode");
        ASSERT_EQ_DBL(b[3], -9.0, 1.0e-12, "dlacpy_ preserves upper subset padding rows");
        ASSERT_EQ_DBL(b[23], -9.0, 1.0e-12, "dlacpy_ preserves the final upper subset padding entry");
    }
}

static void test_dlacpy_lower_subset_nonunit_layout(void) {
    TEST_CASE("Lower subset in a non-unit stride layout copies only active entries");
    {
        char uplo = 'L';
        int m = 4;
        int n = 3;
        int lda = 6;
        int ldb = 6;
        double a[18];
        double b[18];

        fill_dlacpy_source(a, lda, n);
        fill_dlacpy_dest(b, 18, -7.0);

        dlacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(b[0], expected_dlacpy_value(0, 0), 1.0e-12, "dlacpy_ copies the lower subset diagonal entry");
        ASSERT_EQ_DBL(b[1], expected_dlacpy_value(1, 0), 1.0e-12, "dlacpy_ copies the first lower subset off-diagonal entry");
        ASSERT_EQ_DBL(b[3], expected_dlacpy_value(3, 0), 1.0e-12, "dlacpy_ copies the tall lower subset entry");
        ASSERT_EQ_DBL(b[15], expected_dlacpy_value(3, 2), 1.0e-12, "dlacpy_ copies the final lower subset off-diagonal entry");
        ASSERT_EQ_DBL(b[6], -7.0, 1.0e-12, "dlacpy_ preserves upper subset entries in lower mode");
        ASSERT_EQ_DBL(b[4], -7.0, 1.0e-12, "dlacpy_ preserves lower subset padding rows");
        ASSERT_EQ_DBL(b[17], -7.0, 1.0e-12, "dlacpy_ preserves the final lower subset padding entry");
    }
}

static void test_dlacpy_detects_invalid_uplo_nonunit_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit stride layout by copying the full active subset");
    {
        char uplo = 'X';
        int m = 3;
        int n = 4;
        int lda = 5;
        int ldb = 6;
        double a[20];
        double b[24];

        fill_dlacpy_source(a, lda, n);
        fill_dlacpy_dest(b, 24, -5.0);

        dlacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(b[0], expected_dlacpy_value(0, 0), 1.0e-12, "dlacpy_ copies the invalid full subset diagonal entry");
        ASSERT_EQ_DBL(b[1], expected_dlacpy_value(1, 0), 1.0e-12, "dlacpy_ copies the invalid full subset lower entry");
        ASSERT_EQ_DBL(b[6], expected_dlacpy_value(0, 1), 1.0e-12, "dlacpy_ copies the invalid full subset upper entry");
        ASSERT_EQ_DBL(b[20], expected_dlacpy_value(2, 3), 1.0e-12, "dlacpy_ copies the final invalid full subset entry");
        ASSERT_EQ_DBL(b[3], -5.0, 1.0e-12, "dlacpy_ preserves invalid subset padding rows");
        ASSERT_EQ_DBL(b[23], -5.0, 1.0e-12, "dlacpy_ preserves the final invalid subset padding entry");
    }
}

static void test_dlacpy_lowercase_upper_subset_nonunit_layout(void) {
    TEST_CASE("Lowercase u copies the upper active subset in a non-unit stride layout");
    {
        char uplo = 'u';
        int m = 2;
        int n = 4;
        int lda = 4;
        int ldb = 5;
        double a[16];
        double b[20];

        fill_dlacpy_source(a, lda, n);
        fill_dlacpy_dest(b, 20, -3.0);

        dlacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(b[0], expected_dlacpy_value(0, 0), 1.0e-12, "dlacpy_ copies the lowercase upper subset diagonal entry");
        ASSERT_EQ_DBL(b[5], expected_dlacpy_value(0, 1), 1.0e-12, "dlacpy_ copies the lowercase upper subset off-diagonal entry");
        ASSERT_EQ_DBL(b[16], expected_dlacpy_value(1, 3), 1.0e-12, "dlacpy_ copies the trailing lowercase upper subset entry");
        ASSERT_EQ_DBL(b[1], -3.0, 1.0e-12, "dlacpy_ preserves lowercase upper subset lower entries");
        ASSERT_EQ_DBL(b[2], -3.0, 1.0e-12, "dlacpy_ preserves lowercase upper subset padding rows");
        ASSERT_EQ_DBL(b[19], -3.0, 1.0e-12, "dlacpy_ preserves the final lowercase upper subset padding entry");
    }
}

int main(void) {
    srand(42);
    test_dlacpy_upper_subset_nonunit_layout();
    test_dlacpy_lower_subset_nonunit_layout();
    test_dlacpy_detects_invalid_uplo_nonunit_layout();
    test_dlacpy_lowercase_upper_subset_nonunit_layout();
    print_test_summary("dlacpy_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}