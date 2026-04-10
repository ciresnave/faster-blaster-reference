/* Tests for zlacpy_ */
#include "../test_common.h"

extern void zlacpy_(char *uplo, int *m, int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb);

static void test_zlacpy_full_with_padding(void) {
    TEST_SUITE("zlacpy_ full copy");
    TEST_CASE("Copies a complex rectangular matrix correctly when lda and ldb are padded");
    {
        char uplo = 'A';
        int m = 2;
        int n = 3;
        int lda = 4;
        int ldb = 5;
        double _Complex a[12] = {
            __builtin_complex(1.0, 1.25), __builtin_complex(2.0, 2.25), __builtin_complex(90.0, 0.0),
            __builtin_complex(91.0, 0.0), __builtin_complex(3.0, 3.25), __builtin_complex(4.0, 4.25),
            __builtin_complex(92.0, 0.0), __builtin_complex(93.0, 0.0), __builtin_complex(5.0, 5.25),
            __builtin_complex(6.0, 6.25), __builtin_complex(94.0, 0.0), __builtin_complex(95.0, 0.0)};
        double _Complex b[15];

        for (int i = 0; i < 15; i++) {
            b[i] = __builtin_complex(-2.0, -2.0);
        }

        zlacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(creal(b[0]), 1.0, 1.0e-12, "col0 row0 real");
        ASSERT_EQ_DBL(cimag(b[0]), 1.25, 1.0e-12, "col0 row0 imag");
        ASSERT_EQ_DBL(creal(b[1]), 2.0, 1.0e-12, "col0 row1 real");
        ASSERT_EQ_DBL(cimag(b[1]), 2.25, 1.0e-12, "col0 row1 imag");
        ASSERT_EQ_DBL(creal(b[5]), 3.0, 1.0e-12, "col1 row0 real");
        ASSERT_EQ_DBL(cimag(b[5]), 3.25, 1.0e-12, "col1 row0 imag");
        ASSERT_EQ_DBL(creal(b[6]), 4.0, 1.0e-12, "col1 row1 real");
        ASSERT_EQ_DBL(cimag(b[6]), 4.25, 1.0e-12, "col1 row1 imag");
        ASSERT_EQ_DBL(creal(b[10]), 5.0, 1.0e-12, "col2 row0 real");
        ASSERT_EQ_DBL(cimag(b[10]), 5.25, 1.0e-12, "col2 row0 imag");
        ASSERT_EQ_DBL(creal(b[11]), 6.0, 1.0e-12, "col2 row1 real");
        ASSERT_EQ_DBL(cimag(b[11]), 6.25, 1.0e-12, "col2 row1 imag");
        ASSERT_EQ_DBL(creal(b[2]), -2.0, 1.0e-12, "padding real unchanged");
        ASSERT_EQ_DBL(cimag(b[2]), -2.0, 1.0e-12, "padding imag unchanged");
    }
}

static void test_zlacpy_upper(void) {
    TEST_SUITE("zlacpy_ upper");
    TEST_CASE("Copies only the upper triangle");
    {
        char uplo = 'U';
        int m = 3;
        int n = 3;
        int lda = 3;
        int ldb = 3;
        double _Complex a[9] = {__builtin_complex(1.0, 0.0), __builtin_complex(2.0, 0.0), __builtin_complex(3.0, 0.0),
                                __builtin_complex(4.0, 1.0), __builtin_complex(5.0, 1.0), __builtin_complex(6.0, 1.0),
                                __builtin_complex(7.0, 2.0), __builtin_complex(8.0, 2.0), __builtin_complex(9.0, 2.0)};
        double _Complex b[9];

        for (int i = 0; i < 9; i++) {
            b[i] = __builtin_complex(-5.0, -0.5);
        }

        zlacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(creal(b[0]), 1.0, 1.0e-12, "diag00 real");
        ASSERT_EQ_DBL(creal(b[3]), 4.0, 1.0e-12, "upper01 real");
        ASSERT_EQ_DBL(creal(b[6]), 7.0, 1.0e-12, "upper02 real");
        ASSERT_EQ_DBL(creal(b[4]), 5.0, 1.0e-12, "diag11 real");
        ASSERT_EQ_DBL(creal(b[7]), 8.0, 1.0e-12, "upper12 real");
        ASSERT_EQ_DBL(creal(b[8]), 9.0, 1.0e-12, "diag22 real");
        ASSERT_EQ_DBL(creal(b[1]), -5.0, 1.0e-12, "lower10 unchanged");
        ASSERT_EQ_DBL(cimag(b[1]), -0.5, 1.0e-12, "lower10 imag unchanged");
        ASSERT_EQ_DBL(creal(b[5]), -5.0, 1.0e-12, "lower21 unchanged");
        ASSERT_EQ_DBL(cimag(b[5]), -0.5, 1.0e-12, "lower21 imag unchanged");
    }
}

static void test_zlacpy_lower(void) {
    TEST_SUITE("zlacpy_ lower");
    TEST_CASE("Copies only the lower triangle with lowercase uplo");
    {
        char uplo = 'l';
        int m = 3;
        int n = 2;
        int lda = 3;
        int ldb = 3;
        double _Complex a[6] = {__builtin_complex(10.0, 1.0), __builtin_complex(20.0, 2.0),
                                __builtin_complex(30.0, 3.0), __builtin_complex(40.0, 4.0),
                                __builtin_complex(50.0, 5.0), __builtin_complex(60.0, 6.0)};
        double _Complex b[6];

        for (int i = 0; i < 6; i++) {
            b[i] = __builtin_complex(-7.0, -1.0);
        }

        zlacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(creal(b[0]), 10.0, 1.0e-12, "diag00 real");
        ASSERT_EQ_DBL(creal(b[1]), 20.0, 1.0e-12, "lower10 real");
        ASSERT_EQ_DBL(creal(b[2]), 30.0, 1.0e-12, "lower20 real");
        ASSERT_EQ_DBL(creal(b[4]), 50.0, 1.0e-12, "diag11 real");
        ASSERT_EQ_DBL(creal(b[5]), 60.0, 1.0e-12, "lower21 real");
        ASSERT_EQ_DBL(creal(b[3]), -7.0, 1.0e-12, "upper01 unchanged");
        ASSERT_EQ_DBL(cimag(b[3]), -1.0, 1.0e-12, "upper01 imag unchanged");
    }
}

static void test_zlacpy_zero_size(void) {
    TEST_SUITE("zlacpy_ zero size");
    TEST_CASE("Quick return leaves destination unchanged");
    {
        char uplo = 'A';
        int m = 0;
        int n = 2;
        int lda = 1;
        int ldb = 1;
        double _Complex a[1] = {__builtin_complex(1.0, 2.0)};
        double _Complex b[1] = {__builtin_complex(8.0, 9.0)};

        zlacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_DBL(creal(b[0]), 8.0, 1.0e-12, "dest real unchanged");
        ASSERT_EQ_DBL(cimag(b[0]), 9.0, 1.0e-12, "dest imag unchanged");
    }
}

int main(void) {
    srand(42);
    test_zlacpy_full_with_padding();
    test_zlacpy_upper();
    test_zlacpy_lower();
    test_zlacpy_zero_size();
    print_test_summary("zlacpy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
