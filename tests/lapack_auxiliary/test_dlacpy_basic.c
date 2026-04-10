/* Tests for dlacpy_ */
#include "../test_common.h"

extern void dlacpy_(const char *uplo, const int *m, const int *n, const double *a, const int *lda, double *b,
                    const int *ldb);

static void test_dlacpy_full_with_padding(void) {
    TEST_SUITE("dlacpy_ full copy");
    TEST_CASE("Copies a rectangular matrix column-by-column when lda and ldb are padded");
    {
        char uplo = 'A';
        int m = 2;
        int n = 3;
        int lda = 4;
        int ldb = 5;
        double a[12] = {1.0, 2.0, 90.0, 91.0, 3.0, 4.0, 92.0, 93.0, 5.0, 6.0, 94.0, 95.0};
        double b[15];

        for (int i = 0; i < 15; i++) {
            b[i] = -2.0;
        }

        dlacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(b[0], 1.0, 1.0e-12, "col0 row0 copied");
        ASSERT_EQ_DBL(b[1], 2.0, 1.0e-12, "col0 row1 copied");
        ASSERT_EQ_DBL(b[5], 3.0, 1.0e-12, "col1 row0 copied");
        ASSERT_EQ_DBL(b[6], 4.0, 1.0e-12, "col1 row1 copied");
        ASSERT_EQ_DBL(b[10], 5.0, 1.0e-12, "col2 row0 copied");
        ASSERT_EQ_DBL(b[11], 6.0, 1.0e-12, "col2 row1 copied");
        ASSERT_EQ_DBL(b[2], -2.0, 1.0e-12, "col0 padding untouched");
        ASSERT_EQ_DBL(b[7], -2.0, 1.0e-12, "col1 padding untouched");
        ASSERT_EQ_DBL(b[12], -2.0, 1.0e-12, "col2 padding untouched");
    }
}

static void test_dlacpy_upper(void) {
    TEST_SUITE("dlacpy_ upper");
    TEST_CASE("Copies only the upper triangle");
    {
        char uplo = 'U';
        int m = 3;
        int n = 3;
        int lda = 3;
        int ldb = 3;
        double a[9] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0};
        double b[9];

        for (int i = 0; i < 9; i++) {
            b[i] = -4.0;
        }

        dlacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(b[0], 1.0, 1.0e-12, "diag00 copied");
        ASSERT_EQ_DBL(b[3], 4.0, 1.0e-12, "upper01 copied");
        ASSERT_EQ_DBL(b[6], 7.0, 1.0e-12, "upper02 copied");
        ASSERT_EQ_DBL(b[4], 5.0, 1.0e-12, "diag11 copied");
        ASSERT_EQ_DBL(b[7], 8.0, 1.0e-12, "upper12 copied");
        ASSERT_EQ_DBL(b[8], 9.0, 1.0e-12, "diag22 copied");
        ASSERT_EQ_DBL(b[1], -4.0, 1.0e-12, "lower10 unchanged");
        ASSERT_EQ_DBL(b[2], -4.0, 1.0e-12, "lower20 unchanged");
        ASSERT_EQ_DBL(b[5], -4.0, 1.0e-12, "lower21 unchanged");
    }
}

static void test_dlacpy_lower(void) {
    TEST_SUITE("dlacpy_ lower");
    TEST_CASE("Copies only the lower triangle with lowercase uplo");
    {
        char uplo = 'l';
        int m = 3;
        int n = 2;
        int lda = 3;
        int ldb = 3;
        double a[6] = {10.0, 20.0, 30.0, 40.0, 50.0, 60.0};
        double b[6];

        for (int i = 0; i < 6; i++) {
            b[i] = -6.0;
        }

        dlacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(b[0], 10.0, 1.0e-12, "diag00 copied");
        ASSERT_EQ_DBL(b[1], 20.0, 1.0e-12, "lower10 copied");
        ASSERT_EQ_DBL(b[2], 30.0, 1.0e-12, "lower20 copied");
        ASSERT_EQ_DBL(b[4], 50.0, 1.0e-12, "diag11 copied");
        ASSERT_EQ_DBL(b[5], 60.0, 1.0e-12, "lower21 copied");
        ASSERT_EQ_DBL(b[3], -6.0, 1.0e-12, "upper01 unchanged");
    }
}

static void test_dlacpy_zero_size(void) {
    TEST_SUITE("dlacpy_ zero size");
    TEST_CASE("Quick return leaves destination unchanged");
    {
        char uplo = 'A';
        int m = 2;
        int n = 0;
        int lda = 2;
        int ldb = 2;
        double a[1] = {4.0};
        double b[1] = {88.0};

        dlacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(b[0], 88.0, 1.0e-12, "destination unchanged");
    }
}

int main(void) {
    srand(42);
    test_dlacpy_full_with_padding();
    test_dlacpy_upper();
    test_dlacpy_lower();
    test_dlacpy_zero_size();
    print_test_summary("dlacpy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
