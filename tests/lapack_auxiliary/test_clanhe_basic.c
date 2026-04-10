/* Tests for clanhe_ - norm of complex Hermitian matrix */
#include "../test_common.h"
#include <math.h>

extern float clanhe_(char *norm, char *uplo, int *n, float _Complex *a, int *lda, float *work);

static void test_clanhe_zero_size(void) {
    TEST_SUITE("clanhe_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 0;
        int lda = 1;
        float _Complex a[1] = {0.0F + (0.0F * _Complex_I)};
        float work[1] = {0.0F};
        float result = clanhe_(&norm, &uplo, &n, a, &lda, work);
        ASSERT_EQ_FLT(result, 0.0F, 1.0e-6F, "quick return");
    }
}

static void test_clanhe_upper_distinct_norms(void) {
    TEST_SUITE("clanhe_ upper triangle norms");
    TEST_CASE("stored upper triangle defines a Hermitian matrix and ignores lower garbage");
    {
        char max_norm = 'M';
        char one_norm = '1';
        char inf_norm = 'I';
        char fro_norm = 'F';
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        float _Complex a[4] = {3.0F + (4.0F * _Complex_I), 99.0F + (99.0F * _Complex_I), 2.0F + (3.0F * _Complex_I),
                               4.0F - (1.0F * _Complex_I)};
        float work[2] = {0.0F, 0.0F};

        float max_value = clanhe_(&max_norm, &uplo, &n, a, &lda, work);
        float one_value = clanhe_(&one_norm, &uplo, &n, a, &lda, work);
        float inf_value = clanhe_(&inf_norm, &uplo, &n, a, &lda, work);
        float fro_value = clanhe_(&fro_norm, &uplo, &n, a, &lda, work);

        ASSERT_EQ_FLT(max_value, 4.0F, 1.0e-5F, "max norm");
        ASSERT_EQ_FLT(one_value, 4.0F + sqrtf(13.0F), 1.0e-5F, "one norm");
        ASSERT_EQ_FLT(inf_value, 4.0F + sqrtf(13.0F), 1.0e-5F, "infinity norm");
        ASSERT_EQ_FLT(fro_value, sqrtf(51.0F), 1.0e-5F, "Frobenius norm");
    }
}

static void test_clanhe_lower_singleton(void) {
    TEST_SUITE("clanhe_ lower singleton");
    TEST_CASE("1x1 Hermitian matrix uses only the real diagonal part");
    {
        char norm = 'O';
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        float _Complex a[1] = {-6.0F + (8.0F * _Complex_I)};
        float work[1] = {0.0F};
        float result = clanhe_(&norm, &uplo, &n, a, &lda, work);
        ASSERT_EQ_FLT(result, 6.0F, 1.0e-5F, "diagonal imaginary part ignored");
    }
}

int main(void) {
    test_clanhe_zero_size();
    test_clanhe_upper_distinct_norms();
    test_clanhe_lower_singleton();
    print_test_summary("clanhe_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
