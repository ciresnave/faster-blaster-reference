/* Tests for dlanhe_ - norm of Hermitian matrix */
#include "../test_common.h"
#include <math.h>

extern double dlanhe_(char *norm, char *uplo, int *n, double *a, int *lda, double *work);

static void test_dlanhe_zero_size(void) {
    TEST_SUITE("dlanhe_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        char uplo = 'L';
        int n = 0;
        int lda = 1;
        double a[1] = {0.0};
        double work[1] = {0.0};
        double result = dlanhe_(&norm, &uplo, &n, a, &lda, work);
        ASSERT_EQ_DBL(result, 0.0, 1.0e-12, "quick return");
    }
}

static void test_dlanhe_lower_distinct_norms(void) {
    TEST_SUITE("dlanhe_ lower triangle norms");
    TEST_CASE("stored lower triangle defines a symmetric matrix and ignores upper garbage");
    {
        char max_norm = 'm';
        char one_norm = 'O';
        char inf_norm = 'i';
        char fro_norm = 'E';
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        double a[4] = {1.0, 2.0, 99.0, 4.0};
        double work[2] = {0.0, 0.0};

        double max_value = dlanhe_(&max_norm, &uplo, &n, a, &lda, work);
        double one_value = dlanhe_(&one_norm, &uplo, &n, a, &lda, work);
        double inf_value = dlanhe_(&inf_norm, &uplo, &n, a, &lda, work);
        double fro_value = dlanhe_(&fro_norm, &uplo, &n, a, &lda, work);

        ASSERT_EQ_DBL(max_value, 4.0, 1.0e-12, "max norm");
        ASSERT_EQ_DBL(one_value, 6.0, 1.0e-12, "one norm");
        ASSERT_EQ_DBL(inf_value, 6.0, 1.0e-12, "infinity norm");
        ASSERT_EQ_DBL(fro_value, 5.0, 1.0e-12, "Frobenius norm");
    }
}

static void test_dlanhe_upper_singleton(void) {
    TEST_SUITE("dlanhe_ upper singleton");
    TEST_CASE("1x1 upper triangle uses the real diagonal entry");
    {
        char norm = '1';
        char uplo = 'U';
        int n = 1;
        int lda = 1;
        double a[1] = {-6.0};
        double work[1] = {0.0};
        double result = dlanhe_(&norm, &uplo, &n, a, &lda, work);
        ASSERT_EQ_DBL(result, 6.0, 1.0e-12, "singleton norm");
    }
}

int main(void) {
    test_dlanhe_zero_size();
    test_dlanhe_lower_distinct_norms();
    test_dlanhe_upper_singleton();
    print_test_summary("dlanhe_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
