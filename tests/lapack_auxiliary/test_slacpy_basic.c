/* Tests for slacpy_ */
#include "../test_common.h"

extern void slacpy_(const char *uplo, const int *m, const int *n, const float *a, const int *lda, float *b,
                    const int *ldb);

static void test_slacpy_full_with_padding(void) {
    TEST_SUITE("slacpy_ full copy");
    TEST_CASE("Copies a rectangular matrix column-by-column when lda and ldb are padded");
    {
        char uplo = 'A';
        int m = 2;
        int n = 3;
        int lda = 4;
        int ldb = 5;
        float a[12] = {11.0F, 12.0F, 99.0F, 98.0F, 21.0F, 22.0F, 97.0F, 96.0F, 31.0F, 32.0F, 95.0F, 94.0F};
        float b[15];

        for (int i = 0; i < 15; i++) {
            b[i] = -1.0F;
        }

        slacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_FLT(b[0], 11.0F, 1.0e-6F, "col0 row0 copied");
        ASSERT_EQ_FLT(b[1], 12.0F, 1.0e-6F, "col0 row1 copied");
        ASSERT_EQ_FLT(b[5], 21.0F, 1.0e-6F, "col1 row0 copied");
        ASSERT_EQ_FLT(b[6], 22.0F, 1.0e-6F, "col1 row1 copied");
        ASSERT_EQ_FLT(b[10], 31.0F, 1.0e-6F, "col2 row0 copied");
        ASSERT_EQ_FLT(b[11], 32.0F, 1.0e-6F, "col2 row1 copied");
        ASSERT_EQ_FLT(b[2], -1.0F, 1.0e-6F, "col0 padding untouched");
        ASSERT_EQ_FLT(b[7], -1.0F, 1.0e-6F, "col1 padding untouched");
        ASSERT_EQ_FLT(b[12], -1.0F, 1.0e-6F, "col2 padding untouched");
    }
}

static void test_slacpy_upper(void) {
    TEST_SUITE("slacpy_ upper");
    TEST_CASE("Copies only the upper triangle and leaves lower entries unchanged");
    {
        char uplo = 'U';
        int m = 3;
        int n = 3;
        int lda = 3;
        int ldb = 3;
        float a[9] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 8.0F, 9.0F};
        float b[9];

        for (int i = 0; i < 9; i++) {
            b[i] = -5.0F;
        }

        slacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_FLT(b[0], 1.0F, 1.0e-6F, "diag00 copied");
        ASSERT_EQ_FLT(b[3], 4.0F, 1.0e-6F, "upper01 copied");
        ASSERT_EQ_FLT(b[6], 7.0F, 1.0e-6F, "upper02 copied");
        ASSERT_EQ_FLT(b[4], 5.0F, 1.0e-6F, "diag11 copied");
        ASSERT_EQ_FLT(b[7], 8.0F, 1.0e-6F, "upper12 copied");
        ASSERT_EQ_FLT(b[8], 9.0F, 1.0e-6F, "diag22 copied");
        ASSERT_EQ_FLT(b[1], -5.0F, 1.0e-6F, "lower10 unchanged");
        ASSERT_EQ_FLT(b[2], -5.0F, 1.0e-6F, "lower20 unchanged");
        ASSERT_EQ_FLT(b[5], -5.0F, 1.0e-6F, "lower21 unchanged");
    }
}

static void test_slacpy_lower(void) {
    TEST_SUITE("slacpy_ lower");
    TEST_CASE("Copies only the lower triangle with lowercase uplo");
    {
        char uplo = 'l';
        int m = 3;
        int n = 2;
        int lda = 3;
        int ldb = 3;
        float a[6] = {10.0F, 20.0F, 30.0F, 40.0F, 50.0F, 60.0F};
        float b[6];

        for (int i = 0; i < 6; i++) {
            b[i] = -7.0F;
        }

        slacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_FLT(b[0], 10.0F, 1.0e-6F, "diag00 copied");
        ASSERT_EQ_FLT(b[1], 20.0F, 1.0e-6F, "lower10 copied");
        ASSERT_EQ_FLT(b[2], 30.0F, 1.0e-6F, "lower20 copied");
        ASSERT_EQ_FLT(b[4], 50.0F, 1.0e-6F, "diag11 copied");
        ASSERT_EQ_FLT(b[5], 60.0F, 1.0e-6F, "lower21 copied");
        ASSERT_EQ_FLT(b[3], -7.0F, 1.0e-6F, "upper01 unchanged");
    }
}

static void test_slacpy_zero_size(void) {
    TEST_SUITE("slacpy_ zero size");
    TEST_CASE("Quick return leaves destination unchanged");
    {
        char uplo = 'A';
        int m = 0;
        int n = 2;
        int lda = 1;
        int ldb = 1;
        float a[1] = {9.0F};
        float b[1] = {123.0F};

        slacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_FLT(b[0], 123.0F, 1.0e-6F, "destination unchanged");
    }
}

int main(void) {
    srand(42);
    test_slacpy_full_with_padding();
    test_slacpy_upper();
    test_slacpy_lower();
    test_slacpy_zero_size();
    print_test_summary("slacpy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
