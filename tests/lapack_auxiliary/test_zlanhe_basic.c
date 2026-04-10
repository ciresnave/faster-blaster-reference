/* Tests for zlanhe_ - norm of complex Hermitian matrix */
#include "../test_common.h"
#include <math.h>

extern double zlanhe_(char *norm, char *uplo, int *n, double _Complex *a, int *lda, double *work);

static void test_zlanhe_zero_size(void) {
    TEST_SUITE("zlanhe_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        char uplo = 'L';
        int n = 0;
        int lda = 1;
        double _Complex a[1] = {0.0 + (0.0 * _Complex_I)};
        double work[1] = {0.0};
        double result = zlanhe_(&norm, &uplo, &n, a, &lda, work);
        ASSERT_EQ_DBL(result, 0.0, 1.0e-12, "quick return");
    }
}

static void test_zlanhe_lower_distinct_norms(void) {
    TEST_SUITE("zlanhe_ lower triangle norms");
    TEST_CASE("stored lower triangle defines a Hermitian matrix and ignores upper garbage");
    {
        char max_norm = 'm';
        char one_norm = 'O';
        char inf_norm = 'i';
        char fro_norm = 'E';
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        double _Complex a[4] = {3.0 + (4.0 * _Complex_I), 2.0 + (3.0 * _Complex_I), 99.0 + (99.0 * _Complex_I),
                                4.0 - (1.0 * _Complex_I)};
        double work[2] = {0.0, 0.0};

        double max_value = zlanhe_(&max_norm, &uplo, &n, a, &lda, work);
        double one_value = zlanhe_(&one_norm, &uplo, &n, a, &lda, work);
        double inf_value = zlanhe_(&inf_norm, &uplo, &n, a, &lda, work);
        double fro_value = zlanhe_(&fro_norm, &uplo, &n, a, &lda, work);

        ASSERT_EQ_DBL(max_value, 4.0, 1.0e-12, "max norm");
        ASSERT_EQ_DBL(one_value, 4.0 + sqrt(13.0), 1.0e-12, "one norm");
        ASSERT_EQ_DBL(inf_value, 4.0 + sqrt(13.0), 1.0e-12, "infinity norm");
        ASSERT_EQ_DBL(fro_value, sqrt(51.0), 1.0e-12, "Frobenius norm");
    }
}

static void test_zlanhe_upper_singleton(void) {
    TEST_SUITE("zlanhe_ upper singleton");
    TEST_CASE("1x1 Hermitian matrix uses only the real diagonal part");
    {
        char norm = '1';
        char uplo = 'U';
        int n = 1;
        int lda = 1;
        double _Complex a[1] = {-6.0 + (8.0 * _Complex_I)};
        double work[1] = {0.0};
        double result = zlanhe_(&norm, &uplo, &n, a, &lda, work);
        ASSERT_EQ_DBL(result, 6.0, 1.0e-12, "diagonal imaginary part ignored");
    }
}

int main(void) {
    test_zlanhe_zero_size();
    test_zlanhe_lower_distinct_norms();
    test_zlanhe_upper_singleton();
    print_test_summary("zlanhe_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
