/* Tests for clacpy_ */
#include "../test_common.h"

extern void clacpy_(char *uplo, int *m, int *n, float _Complex *a, int *lda, float _Complex *b, int *ldb);

static void test_clacpy_full_with_padding(void) {
    TEST_SUITE("clacpy_ full copy");
    TEST_CASE("Copies a complex rectangular matrix correctly when lda and ldb are padded");
    {
        char uplo = 'A';
        int m = 2;
        int n = 3;
        int lda = 4;
        int ldb = 5;
        float _Complex a[12] = {
            __builtin_complex(1.0F, 1.5F),  __builtin_complex(2.0F, 2.5F),  __builtin_complex(90.0F, 0.0F),
            __builtin_complex(91.0F, 0.0F), __builtin_complex(3.0F, 3.5F),  __builtin_complex(4.0F, 4.5F),
            __builtin_complex(92.0F, 0.0F), __builtin_complex(93.0F, 0.0F), __builtin_complex(5.0F, 5.5F),
            __builtin_complex(6.0F, 6.5F),  __builtin_complex(94.0F, 0.0F), __builtin_complex(95.0F, 0.0F)};
        float _Complex b[15];

        for (int i = 0; i < 15; i++) {
            b[i] = __builtin_complex(-1.0F, -1.0F);
        }

        clacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_FLT(crealf(b[0]), 1.0F, 1.0e-6F, "col0 row0 real");
        ASSERT_EQ_FLT(cimagf(b[0]), 1.5F, 1.0e-6F, "col0 row0 imag");
        ASSERT_EQ_FLT(crealf(b[1]), 2.0F, 1.0e-6F, "col0 row1 real");
        ASSERT_EQ_FLT(cimagf(b[1]), 2.5F, 1.0e-6F, "col0 row1 imag");
        ASSERT_EQ_FLT(crealf(b[5]), 3.0F, 1.0e-6F, "col1 row0 real");
        ASSERT_EQ_FLT(cimagf(b[5]), 3.5F, 1.0e-6F, "col1 row0 imag");
        ASSERT_EQ_FLT(crealf(b[6]), 4.0F, 1.0e-6F, "col1 row1 real");
        ASSERT_EQ_FLT(cimagf(b[6]), 4.5F, 1.0e-6F, "col1 row1 imag");
        ASSERT_EQ_FLT(crealf(b[10]), 5.0F, 1.0e-6F, "col2 row0 real");
        ASSERT_EQ_FLT(cimagf(b[10]), 5.5F, 1.0e-6F, "col2 row0 imag");
        ASSERT_EQ_FLT(crealf(b[11]), 6.0F, 1.0e-6F, "col2 row1 real");
        ASSERT_EQ_FLT(cimagf(b[11]), 6.5F, 1.0e-6F, "col2 row1 imag");
        ASSERT_EQ_FLT(crealf(b[2]), -1.0F, 1.0e-6F, "padding real unchanged");
        ASSERT_EQ_FLT(cimagf(b[2]), -1.0F, 1.0e-6F, "padding imag unchanged");
    }
}

static void test_clacpy_upper(void) {
    TEST_SUITE("clacpy_ upper");
    TEST_CASE("Copies only the upper triangle");
    {
        char uplo = 'U';
        int m = 3;
        int n = 3;
        int lda = 3;
        int ldb = 3;
        float _Complex a[9] = {
            __builtin_complex(1.0F, 0.0F), __builtin_complex(2.0F, 0.0F), __builtin_complex(3.0F, 0.0F),
            __builtin_complex(4.0F, 1.0F), __builtin_complex(5.0F, 1.0F), __builtin_complex(6.0F, 1.0F),
            __builtin_complex(7.0F, 2.0F), __builtin_complex(8.0F, 2.0F), __builtin_complex(9.0F, 2.0F)};
        float _Complex b[9];

        for (int i = 0; i < 9; i++) {
            b[i] = __builtin_complex(-5.0F, -0.5F);
        }

        clacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_FLT(crealf(b[0]), 1.0F, 1.0e-6F, "diag00 real");
        ASSERT_EQ_FLT(crealf(b[3]), 4.0F, 1.0e-6F, "upper01 real");
        ASSERT_EQ_FLT(crealf(b[6]), 7.0F, 1.0e-6F, "upper02 real");
        ASSERT_EQ_FLT(crealf(b[4]), 5.0F, 1.0e-6F, "diag11 real");
        ASSERT_EQ_FLT(crealf(b[7]), 8.0F, 1.0e-6F, "upper12 real");
        ASSERT_EQ_FLT(crealf(b[8]), 9.0F, 1.0e-6F, "diag22 real");
        ASSERT_EQ_FLT(crealf(b[1]), -5.0F, 1.0e-6F, "lower10 unchanged");
        ASSERT_EQ_FLT(cimagf(b[1]), -0.5F, 1.0e-6F, "lower10 imag unchanged");
        ASSERT_EQ_FLT(crealf(b[5]), -5.0F, 1.0e-6F, "lower21 unchanged");
        ASSERT_EQ_FLT(cimagf(b[5]), -0.5F, 1.0e-6F, "lower21 imag unchanged");
    }
}

static void test_clacpy_lower(void) {
    TEST_SUITE("clacpy_ lower");
    TEST_CASE("Copies only the lower triangle with lowercase uplo");
    {
        char uplo = 'l';
        int m = 3;
        int n = 2;
        int lda = 3;
        int ldb = 3;
        float _Complex a[6] = {__builtin_complex(10.0F, 1.0F), __builtin_complex(20.0F, 2.0F),
                               __builtin_complex(30.0F, 3.0F), __builtin_complex(40.0F, 4.0F),
                               __builtin_complex(50.0F, 5.0F), __builtin_complex(60.0F, 6.0F)};
        float _Complex b[6];

        for (int i = 0; i < 6; i++) {
            b[i] = __builtin_complex(-7.0F, -1.0F);
        }

        clacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_FLT(crealf(b[0]), 10.0F, 1.0e-6F, "diag00 real");
        ASSERT_EQ_FLT(crealf(b[1]), 20.0F, 1.0e-6F, "lower10 real");
        ASSERT_EQ_FLT(crealf(b[2]), 30.0F, 1.0e-6F, "lower20 real");
        ASSERT_EQ_FLT(crealf(b[4]), 50.0F, 1.0e-6F, "diag11 real");
        ASSERT_EQ_FLT(crealf(b[5]), 60.0F, 1.0e-6F, "lower21 real");
        ASSERT_EQ_FLT(crealf(b[3]), -7.0F, 1.0e-6F, "upper01 unchanged");
        ASSERT_EQ_FLT(cimagf(b[3]), -1.0F, 1.0e-6F, "upper01 imag unchanged");
    }
}

static void test_clacpy_zero_size(void) {
    TEST_SUITE("clacpy_ zero size");
    TEST_CASE("Quick return leaves destination unchanged");
    {
        char uplo = 'A';
        int m = 0;
        int n = 2;
        int lda = 1;
        int ldb = 1;
        float _Complex a[1] = {__builtin_complex(1.0F, 2.0F)};
        float _Complex b[1] = {__builtin_complex(8.0F, 9.0F)};

        clacpy_(&uplo, &m, &n, a, &lda, b, &ldb);

        ASSERT_EQ_FLT(crealf(b[0]), 8.0F, 1.0e-6F, "dest real unchanged");
        ASSERT_EQ_FLT(cimagf(b[0]), 9.0F, 1.0e-6F, "dest imag unchanged");
    }
}

int main(void) {
    srand(42);
    test_clacpy_full_with_padding();
    test_clacpy_upper();
    test_clacpy_lower();
    test_clacpy_zero_size();
    print_test_summary("clacpy_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
