/* Additional deterministic tests for zlacpy_. */
#include "../test_common.h"

#define ZC(re, im) __builtin_complex((double)(re), (double)(im))

extern void zlacpy_(char *uplo, int *m, int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb);

static double _Complex expected_zlacpy_value(int row, int col) {
    return ZC(((100 * (col + 1)) + (row + 1)), ((10 * (col + 1)) + (row + 1)));
}

static void fill_zlacpy_source(double _Complex *matrix, int lda, int n) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < lda; ++row) {
            matrix[row + (col * lda)] = expected_zlacpy_value(row, col);
        }
    }
}

static void fill_zlacpy_dest(double _Complex *matrix, int size, double _Complex value) {
    for (int index = 0; index < size; ++index) {
        matrix[index] = value;
    }
}

static void test_zlacpy_upper_subset_nonunit_layout(void) {
    TEST_SUITE("zlacpy_ v2");

    TEST_CASE("Upper subset in a non-unit stride layout copies only active entries");
    {
        char uplo = 'U';
        int m = 3;
        int n = 4;
        int lda = 5;
        int ldb = 6;
        double _Complex a[20];
        double _Complex b[24];

        fill_zlacpy_source(a, lda, n);
        fill_zlacpy_dest(b, 24, ZC(-9.0, -1.0));

        zlacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(creal(b[0]), creal(expected_zlacpy_value(0, 0)), 1.0e-12, "zlacpy_ copies the upper subset diagonal real entry");
        ASSERT_EQ_DBL(cimag(b[0]), cimag(expected_zlacpy_value(0, 0)), 1.0e-12, "zlacpy_ copies the upper subset diagonal imaginary entry");
        ASSERT_EQ_DBL(creal(b[6]), creal(expected_zlacpy_value(0, 1)), 1.0e-12, "zlacpy_ copies the first upper subset real entry");
        ASSERT_EQ_DBL(cimag(b[6]), cimag(expected_zlacpy_value(0, 1)), 1.0e-12, "zlacpy_ copies the first upper subset imaginary entry");
        ASSERT_EQ_DBL(creal(b[20]), creal(expected_zlacpy_value(2, 3)), 1.0e-12, "zlacpy_ copies the final upper subset real entry");
        ASSERT_EQ_DBL(cimag(b[20]), cimag(expected_zlacpy_value(2, 3)), 1.0e-12, "zlacpy_ copies the final upper subset imaginary entry");
        ASSERT_EQ_DBL(creal(b[1]), -9.0, 1.0e-12, "zlacpy_ preserves lower subset real entries in upper mode");
        ASSERT_EQ_DBL(cimag(b[1]), -1.0, 1.0e-12, "zlacpy_ preserves lower subset imaginary entries in upper mode");
        ASSERT_EQ_DBL(creal(b[23]), -9.0, 1.0e-12, "zlacpy_ preserves upper subset padding real entries");
        ASSERT_EQ_DBL(cimag(b[23]), -1.0, 1.0e-12, "zlacpy_ preserves upper subset padding imaginary entries");
    }
}

static void test_zlacpy_lower_subset_nonunit_layout(void) {
    TEST_CASE("Lower subset in a non-unit stride layout copies only active entries");
    {
        char uplo = 'L';
        int m = 4;
        int n = 3;
        int lda = 6;
        int ldb = 6;
        double _Complex a[18];
        double _Complex b[18];

        fill_zlacpy_source(a, lda, n);
        fill_zlacpy_dest(b, 18, ZC(-7.0, -2.0));

        zlacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(creal(b[0]), creal(expected_zlacpy_value(0, 0)), 1.0e-12, "zlacpy_ copies the lower subset diagonal real entry");
        ASSERT_EQ_DBL(cimag(b[0]), cimag(expected_zlacpy_value(0, 0)), 1.0e-12, "zlacpy_ copies the lower subset diagonal imaginary entry");
        ASSERT_EQ_DBL(creal(b[1]), creal(expected_zlacpy_value(1, 0)), 1.0e-12, "zlacpy_ copies the first lower subset real entry");
        ASSERT_EQ_DBL(cimag(b[1]), cimag(expected_zlacpy_value(1, 0)), 1.0e-12, "zlacpy_ copies the first lower subset imaginary entry");
        ASSERT_EQ_DBL(creal(b[15]), creal(expected_zlacpy_value(3, 2)), 1.0e-12, "zlacpy_ copies the final lower subset real entry");
        ASSERT_EQ_DBL(cimag(b[15]), cimag(expected_zlacpy_value(3, 2)), 1.0e-12, "zlacpy_ copies the final lower subset imaginary entry");
        ASSERT_EQ_DBL(creal(b[6]), -7.0, 1.0e-12, "zlacpy_ preserves upper subset real entries in lower mode");
        ASSERT_EQ_DBL(cimag(b[6]), -2.0, 1.0e-12, "zlacpy_ preserves upper subset imaginary entries in lower mode");
        ASSERT_EQ_DBL(creal(b[17]), -7.0, 1.0e-12, "zlacpy_ preserves lower subset padding real entries");
        ASSERT_EQ_DBL(cimag(b[17]), -2.0, 1.0e-12, "zlacpy_ preserves lower subset padding imaginary entries");
    }
}

static void test_zlacpy_detects_invalid_uplo_nonunit_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit stride layout by copying the full active subset");
    {
        char uplo = 'X';
        int m = 3;
        int n = 4;
        int lda = 5;
        int ldb = 6;
        double _Complex a[20];
        double _Complex b[24];

        fill_zlacpy_source(a, lda, n);
        fill_zlacpy_dest(b, 24, ZC(-5.0, -4.0));

        zlacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(creal(b[0]), creal(expected_zlacpy_value(0, 0)), 1.0e-12, "zlacpy_ copies the invalid full subset diagonal real entry");
        ASSERT_EQ_DBL(cimag(b[0]), cimag(expected_zlacpy_value(0, 0)), 1.0e-12, "zlacpy_ copies the invalid full subset diagonal imaginary entry");
        ASSERT_EQ_DBL(creal(b[1]), creal(expected_zlacpy_value(1, 0)), 1.0e-12, "zlacpy_ copies the invalid full subset lower real entry");
        ASSERT_EQ_DBL(cimag(b[1]), cimag(expected_zlacpy_value(1, 0)), 1.0e-12, "zlacpy_ copies the invalid full subset lower imaginary entry");
        ASSERT_EQ_DBL(creal(b[6]), creal(expected_zlacpy_value(0, 1)), 1.0e-12, "zlacpy_ copies the invalid full subset upper real entry");
        ASSERT_EQ_DBL(cimag(b[6]), cimag(expected_zlacpy_value(0, 1)), 1.0e-12, "zlacpy_ copies the invalid full subset upper imaginary entry");
        ASSERT_EQ_DBL(creal(b[23]), -5.0, 1.0e-12, "zlacpy_ preserves invalid subset padding real entries");
        ASSERT_EQ_DBL(cimag(b[23]), -4.0, 1.0e-12, "zlacpy_ preserves invalid subset padding imaginary entries");
    }
}

static void test_zlacpy_lowercase_upper_subset_nonunit_layout(void) {
    TEST_CASE("Lowercase u copies the upper active subset in a non-unit stride layout");
    {
        char uplo = 'u';
        int m = 2;
        int n = 4;
        int lda = 4;
        int ldb = 5;
        double _Complex a[16];
        double _Complex b[20];

        fill_zlacpy_source(a, lda, n);
        fill_zlacpy_dest(b, 20, ZC(-3.0, -6.0));

        zlacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(creal(b[0]), creal(expected_zlacpy_value(0, 0)), 1.0e-12, "zlacpy_ copies the lowercase upper subset diagonal real entry");
        ASSERT_EQ_DBL(cimag(b[0]), cimag(expected_zlacpy_value(0, 0)), 1.0e-12, "zlacpy_ copies the lowercase upper subset diagonal imaginary entry");
        ASSERT_EQ_DBL(creal(b[5]), creal(expected_zlacpy_value(0, 1)), 1.0e-12, "zlacpy_ copies the lowercase upper subset real entry");
        ASSERT_EQ_DBL(cimag(b[5]), cimag(expected_zlacpy_value(0, 1)), 1.0e-12, "zlacpy_ copies the lowercase upper subset imaginary entry");
        ASSERT_EQ_DBL(creal(b[16]), creal(expected_zlacpy_value(1, 3)), 1.0e-12, "zlacpy_ copies the trailing lowercase upper subset real entry");
        ASSERT_EQ_DBL(cimag(b[16]), cimag(expected_zlacpy_value(1, 3)), 1.0e-12, "zlacpy_ copies the trailing lowercase upper subset imaginary entry");
        ASSERT_EQ_DBL(creal(b[1]), -3.0, 1.0e-12, "zlacpy_ preserves lowercase upper subset lower real entries");
        ASSERT_EQ_DBL(cimag(b[1]), -6.0, 1.0e-12, "zlacpy_ preserves lowercase upper subset lower imaginary entries");
        ASSERT_EQ_DBL(creal(b[19]), -3.0, 1.0e-12, "zlacpy_ preserves lowercase upper subset padding real entries");
        ASSERT_EQ_DBL(cimag(b[19]), -6.0, 1.0e-12, "zlacpy_ preserves lowercase upper subset padding imaginary entries");
    }
}

int main(void) {
    srand(42);
    test_zlacpy_upper_subset_nonunit_layout();
    test_zlacpy_lower_subset_nonunit_layout();
    test_zlacpy_detects_invalid_uplo_nonunit_layout();
    test_zlacpy_lowercase_upper_subset_nonunit_layout();
    print_test_summary("zlacpy_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}