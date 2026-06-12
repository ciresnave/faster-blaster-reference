/* Additional deterministic tests for clacpy_. */
#include "../test_common.h"

#define FC(re, im) __builtin_complex((float)(re), (float)(im))

extern void clacpy_(char *uplo, int *m, int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb);

static float _Complex expected_clacpy_value(int row, int col) {
    return FC(((100 * (col + 1)) + (row + 1)), ((10 * (col + 1)) + (row + 1)));
}

static void fill_clacpy_source(float _Complex *matrix, int lda, int n) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < lda; ++row) {
            matrix[row + (col * lda)] = expected_clacpy_value(row, col);
        }
    }
}

static void fill_clacpy_dest(float _Complex *matrix, int size, float _Complex value) {
    for (int index = 0; index < size; ++index) {
        matrix[index] = value;
    }
}

static void test_clacpy_upper_subset_nonunit_layout(void) {
    TEST_SUITE("clacpy_ v2");

    TEST_CASE("Upper subset in a non-unit stride layout copies only active entries");
    {
        char uplo = 'U';
        int m = 3;
        int n = 4;
        int lda = 5;
        int ldb = 6;
        float _Complex a[20];
        float _Complex b[24];

        fill_clacpy_source(a, lda, n);
        fill_clacpy_dest(b, 24, FC(-9.0F, -1.0F));

        clacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_FLT(crealf(b[0]), crealf(expected_clacpy_value(0, 0)), 1.0e-6F, "clacpy_ copies the upper subset diagonal real entry");
        ASSERT_EQ_FLT(cimagf(b[0]), cimagf(expected_clacpy_value(0, 0)), 1.0e-6F, "clacpy_ copies the upper subset diagonal imaginary entry");
        ASSERT_EQ_FLT(crealf(b[6]), crealf(expected_clacpy_value(0, 1)), 1.0e-6F, "clacpy_ copies the first upper subset real entry");
        ASSERT_EQ_FLT(cimagf(b[6]), cimagf(expected_clacpy_value(0, 1)), 1.0e-6F, "clacpy_ copies the first upper subset imaginary entry");
        ASSERT_EQ_FLT(crealf(b[20]), crealf(expected_clacpy_value(2, 3)), 1.0e-6F, "clacpy_ copies the final upper subset real entry");
        ASSERT_EQ_FLT(cimagf(b[20]), cimagf(expected_clacpy_value(2, 3)), 1.0e-6F, "clacpy_ copies the final upper subset imaginary entry");
        ASSERT_EQ_FLT(crealf(b[1]), -9.0F, 1.0e-6F, "clacpy_ preserves lower subset real entries in upper mode");
        ASSERT_EQ_FLT(cimagf(b[1]), -1.0F, 1.0e-6F, "clacpy_ preserves lower subset imaginary entries in upper mode");
        ASSERT_EQ_FLT(crealf(b[23]), -9.0F, 1.0e-6F, "clacpy_ preserves upper subset padding real entries");
        ASSERT_EQ_FLT(cimagf(b[23]), -1.0F, 1.0e-6F, "clacpy_ preserves upper subset padding imaginary entries");
    }
}

static void test_clacpy_lower_subset_nonunit_layout(void) {
    TEST_CASE("Lower subset in a non-unit stride layout copies only active entries");
    {
        char uplo = 'L';
        int m = 4;
        int n = 3;
        int lda = 6;
        int ldb = 6;
        float _Complex a[18];
        float _Complex b[18];

        fill_clacpy_source(a, lda, n);
        fill_clacpy_dest(b, 18, FC(-7.0F, -2.0F));

        clacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_FLT(crealf(b[0]), crealf(expected_clacpy_value(0, 0)), 1.0e-6F, "clacpy_ copies the lower subset diagonal real entry");
        ASSERT_EQ_FLT(cimagf(b[0]), cimagf(expected_clacpy_value(0, 0)), 1.0e-6F, "clacpy_ copies the lower subset diagonal imaginary entry");
        ASSERT_EQ_FLT(crealf(b[1]), crealf(expected_clacpy_value(1, 0)), 1.0e-6F, "clacpy_ copies the first lower subset real entry");
        ASSERT_EQ_FLT(cimagf(b[1]), cimagf(expected_clacpy_value(1, 0)), 1.0e-6F, "clacpy_ copies the first lower subset imaginary entry");
        ASSERT_EQ_FLT(crealf(b[15]), crealf(expected_clacpy_value(3, 2)), 1.0e-6F, "clacpy_ copies the final lower subset real entry");
        ASSERT_EQ_FLT(cimagf(b[15]), cimagf(expected_clacpy_value(3, 2)), 1.0e-6F, "clacpy_ copies the final lower subset imaginary entry");
        ASSERT_EQ_FLT(crealf(b[6]), -7.0F, 1.0e-6F, "clacpy_ preserves upper subset real entries in lower mode");
        ASSERT_EQ_FLT(cimagf(b[6]), -2.0F, 1.0e-6F, "clacpy_ preserves upper subset imaginary entries in lower mode");
        ASSERT_EQ_FLT(crealf(b[17]), -7.0F, 1.0e-6F, "clacpy_ preserves lower subset padding real entries");
        ASSERT_EQ_FLT(cimagf(b[17]), -2.0F, 1.0e-6F, "clacpy_ preserves lower subset padding imaginary entries");
    }
}

static void test_clacpy_detects_invalid_uplo_nonunit_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit stride layout by copying the full active subset");
    {
        char uplo = 'X';
        int m = 3;
        int n = 4;
        int lda = 5;
        int ldb = 6;
        float _Complex a[20];
        float _Complex b[24];

        fill_clacpy_source(a, lda, n);
        fill_clacpy_dest(b, 24, FC(-5.0F, -4.0F));

        clacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_FLT(crealf(b[0]), crealf(expected_clacpy_value(0, 0)), 1.0e-6F, "clacpy_ copies the invalid full subset diagonal real entry");
        ASSERT_EQ_FLT(cimagf(b[0]), cimagf(expected_clacpy_value(0, 0)), 1.0e-6F, "clacpy_ copies the invalid full subset diagonal imaginary entry");
        ASSERT_EQ_FLT(crealf(b[1]), crealf(expected_clacpy_value(1, 0)), 1.0e-6F, "clacpy_ copies the invalid full subset lower real entry");
        ASSERT_EQ_FLT(cimagf(b[1]), cimagf(expected_clacpy_value(1, 0)), 1.0e-6F, "clacpy_ copies the invalid full subset lower imaginary entry");
        ASSERT_EQ_FLT(crealf(b[6]), crealf(expected_clacpy_value(0, 1)), 1.0e-6F, "clacpy_ copies the invalid full subset upper real entry");
        ASSERT_EQ_FLT(cimagf(b[6]), cimagf(expected_clacpy_value(0, 1)), 1.0e-6F, "clacpy_ copies the invalid full subset upper imaginary entry");
        ASSERT_EQ_FLT(crealf(b[23]), -5.0F, 1.0e-6F, "clacpy_ preserves invalid subset padding real entries");
        ASSERT_EQ_FLT(cimagf(b[23]), -4.0F, 1.0e-6F, "clacpy_ preserves invalid subset padding imaginary entries");
    }
}

static void test_clacpy_lowercase_upper_subset_nonunit_layout(void) {
    TEST_CASE("Lowercase u copies the upper active subset in a non-unit stride layout");
    {
        char uplo = 'u';
        int m = 2;
        int n = 4;
        int lda = 4;
        int ldb = 5;
        float _Complex a[16];
        float _Complex b[20];

        fill_clacpy_source(a, lda, n);
        fill_clacpy_dest(b, 20, FC(-3.0F, -6.0F));

        clacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_FLT(crealf(b[0]), crealf(expected_clacpy_value(0, 0)), 1.0e-6F, "clacpy_ copies the lowercase upper subset diagonal real entry");
        ASSERT_EQ_FLT(cimagf(b[0]), cimagf(expected_clacpy_value(0, 0)), 1.0e-6F, "clacpy_ copies the lowercase upper subset diagonal imaginary entry");
        ASSERT_EQ_FLT(crealf(b[5]), crealf(expected_clacpy_value(0, 1)), 1.0e-6F, "clacpy_ copies the lowercase upper subset real entry");
        ASSERT_EQ_FLT(cimagf(b[5]), cimagf(expected_clacpy_value(0, 1)), 1.0e-6F, "clacpy_ copies the lowercase upper subset imaginary entry");
        ASSERT_EQ_FLT(crealf(b[16]), crealf(expected_clacpy_value(1, 3)), 1.0e-6F, "clacpy_ copies the trailing lowercase upper subset real entry");
        ASSERT_EQ_FLT(cimagf(b[16]), cimagf(expected_clacpy_value(1, 3)), 1.0e-6F, "clacpy_ copies the trailing lowercase upper subset imaginary entry");
        ASSERT_EQ_FLT(crealf(b[1]), -3.0F, 1.0e-6F, "clacpy_ preserves lowercase upper subset lower real entries");
        ASSERT_EQ_FLT(cimagf(b[1]), -6.0F, 1.0e-6F, "clacpy_ preserves lowercase upper subset lower imaginary entries");
        ASSERT_EQ_FLT(crealf(b[19]), -3.0F, 1.0e-6F, "clacpy_ preserves lowercase upper subset padding real entries");
        ASSERT_EQ_FLT(cimagf(b[19]), -6.0F, 1.0e-6F, "clacpy_ preserves lowercase upper subset padding imaginary entries");
    }
}

int main(void) {
    srand(42);
    test_clacpy_upper_subset_nonunit_layout();
    test_clacpy_lower_subset_nonunit_layout();
    test_clacpy_detects_invalid_uplo_nonunit_layout();
    test_clacpy_lowercase_upper_subset_nonunit_layout();
    print_test_summary("clacpy_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}