/* Tests for zlaset_ */
#include "../test_common.h"

extern void zlaset_(char *uplo, int *m, int *n, double _Complex *alpha, double _Complex *beta, double _Complex *a,
                    int *lda);

static void test_zlaset_full_rectangular(void) {
    TEST_SUITE("zlaset_ full rectangular");
    TEST_CASE("Full 3x2 matrix uses complex alpha off-diagonal and beta on diagonal");
    {
        char uplo = 'A';
        int m = 3;
        int n = 2;
        int lda = 3;
        double _Complex alpha = __builtin_complex(1.5, -2.0);
        double _Complex beta = __builtin_complex(-4.0, 6.0);
        double _Complex a[6];

        for (int i = 0; i < 6; i++) {
            a[i] = __builtin_complex(12.0, 12.0);
        }

        zlaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_DBL(creal(a[0]), -4.0, 1.0e-12, "a00 real");
        ASSERT_EQ_DBL(cimag(a[0]), 6.0, 1.0e-12, "a00 imag");
        ASSERT_EQ_DBL(creal(a[1]), 1.5, 1.0e-12, "a10 real");
        ASSERT_EQ_DBL(cimag(a[1]), -2.0, 1.0e-12, "a10 imag");
        ASSERT_EQ_DBL(creal(a[2]), 1.5, 1.0e-12, "a20 real");
        ASSERT_EQ_DBL(cimag(a[2]), -2.0, 1.0e-12, "a20 imag");
        ASSERT_EQ_DBL(creal(a[3]), 1.5, 1.0e-12, "a01 real");
        ASSERT_EQ_DBL(cimag(a[3]), -2.0, 1.0e-12, "a01 imag");
        ASSERT_EQ_DBL(creal(a[4]), -4.0, 1.0e-12, "a11 real");
        ASSERT_EQ_DBL(cimag(a[4]), 6.0, 1.0e-12, "a11 imag");
        ASSERT_EQ_DBL(creal(a[5]), 1.5, 1.0e-12, "a21 real");
        ASSERT_EQ_DBL(cimag(a[5]), -2.0, 1.0e-12, "a21 imag");
    }
}

static void test_zlaset_upper(void) {
    TEST_SUITE("zlaset_ upper");
    TEST_CASE("Upper triangle write leaves lower triangle unchanged");
    {
        char uplo = 'U';
        int m = 3;
        int n = 3;
        int lda = 3;
        double _Complex alpha = __builtin_complex(2.0, 5.0);
        double _Complex beta = __builtin_complex(7.0, -1.0);
        double _Complex a[9];

        for (int i = 0; i < 9; i++) {
            a[i] = __builtin_complex(-8.0, 0.5);
        }

        zlaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_DBL(creal(a[0]), 7.0, 1.0e-12, "diag00 real");
        ASSERT_EQ_DBL(cimag(a[0]), -1.0, 1.0e-12, "diag00 imag");
        ASSERT_EQ_DBL(creal(a[4]), 7.0, 1.0e-12, "diag11 real");
        ASSERT_EQ_DBL(cimag(a[4]), -1.0, 1.0e-12, "diag11 imag");
        ASSERT_EQ_DBL(creal(a[8]), 7.0, 1.0e-12, "diag22 real");
        ASSERT_EQ_DBL(cimag(a[8]), -1.0, 1.0e-12, "diag22 imag");
        ASSERT_EQ_DBL(creal(a[3]), 2.0, 1.0e-12, "upper01 real");
        ASSERT_EQ_DBL(cimag(a[3]), 5.0, 1.0e-12, "upper01 imag");
        ASSERT_EQ_DBL(creal(a[6]), 2.0, 1.0e-12, "upper02 real");
        ASSERT_EQ_DBL(cimag(a[6]), 5.0, 1.0e-12, "upper02 imag");
        ASSERT_EQ_DBL(creal(a[7]), 2.0, 1.0e-12, "upper12 real");
        ASSERT_EQ_DBL(cimag(a[7]), 5.0, 1.0e-12, "upper12 imag");
        ASSERT_EQ_DBL(creal(a[1]), -8.0, 1.0e-12, "lower10 real unchanged");
        ASSERT_EQ_DBL(cimag(a[1]), 0.5, 1.0e-12, "lower10 imag unchanged");
        ASSERT_EQ_DBL(creal(a[5]), -8.0, 1.0e-12, "lower21 real unchanged");
        ASSERT_EQ_DBL(cimag(a[5]), 0.5, 1.0e-12, "lower21 imag unchanged");
    }
}

static void test_zlaset_lower_lowercase(void) {
    TEST_SUITE("zlaset_ lower");
    TEST_CASE("Lowercase l updates lower triangle and preserves upper");
    {
        char uplo = 'l';
        int m = 3;
        int n = 3;
        int lda = 3;
        double _Complex alpha = __builtin_complex(-3.0, 4.0);
        double _Complex beta = __builtin_complex(2.0, 9.0);
        double _Complex a[9];

        for (int i = 0; i < 9; i++) {
            a[i] = __builtin_complex(15.0, -0.25);
        }

        zlaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_DBL(creal(a[0]), 2.0, 1.0e-12, "diag00 real");
        ASSERT_EQ_DBL(cimag(a[0]), 9.0, 1.0e-12, "diag00 imag");
        ASSERT_EQ_DBL(creal(a[4]), 2.0, 1.0e-12, "diag11 real");
        ASSERT_EQ_DBL(cimag(a[4]), 9.0, 1.0e-12, "diag11 imag");
        ASSERT_EQ_DBL(creal(a[8]), 2.0, 1.0e-12, "diag22 real");
        ASSERT_EQ_DBL(cimag(a[8]), 9.0, 1.0e-12, "diag22 imag");
        ASSERT_EQ_DBL(creal(a[1]), -3.0, 1.0e-12, "lower10 real");
        ASSERT_EQ_DBL(cimag(a[1]), 4.0, 1.0e-12, "lower10 imag");
        ASSERT_EQ_DBL(creal(a[2]), -3.0, 1.0e-12, "lower20 real");
        ASSERT_EQ_DBL(cimag(a[2]), 4.0, 1.0e-12, "lower20 imag");
        ASSERT_EQ_DBL(creal(a[5]), -3.0, 1.0e-12, "lower21 real");
        ASSERT_EQ_DBL(cimag(a[5]), 4.0, 1.0e-12, "lower21 imag");
        ASSERT_EQ_DBL(creal(a[3]), 15.0, 1.0e-12, "upper01 real unchanged");
        ASSERT_EQ_DBL(cimag(a[3]), -0.25, 1.0e-12, "upper01 imag unchanged");
        ASSERT_EQ_DBL(creal(a[7]), 15.0, 1.0e-12, "upper12 real unchanged");
        ASSERT_EQ_DBL(cimag(a[7]), -0.25, 1.0e-12, "upper12 imag unchanged");
    }
}

static void test_zlaset_zero_size(void) {
    TEST_SUITE("zlaset_ zero size");
    TEST_CASE("Zero rows returns without touching storage");
    {
        char uplo = 'A';
        int m = 0;
        int n = 2;
        int lda = 1;
        double _Complex alpha = __builtin_complex(1.0, 1.0);
        double _Complex beta = __builtin_complex(2.0, 2.0);
        double _Complex a[1] = {__builtin_complex(33.0, -7.0)};

        zlaset_(&uplo, &m, &n, &alpha, &beta, a, &lda);

        ASSERT_EQ_DBL(creal(a[0]), 33.0, 1.0e-12, "storage real unchanged");
        ASSERT_EQ_DBL(cimag(a[0]), -7.0, 1.0e-12, "storage imag unchanged");
    }
}

int main(void) {
    srand(42);
    test_zlaset_full_rectangular();
    test_zlaset_upper();
    test_zlaset_lower_lowercase();
    test_zlaset_zero_size();
    print_test_summary("zlaset_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
