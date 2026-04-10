/* Tests for slanhe_ - norm of Hermitian matrix */
#include "../test_common.h"
#include <math.h>

extern float slanhe_(char *norm, char *uplo, int *n, float *a, int *lda, float *work);

static void test_slanhe_zero_size(void) {
    TEST_SUITE("slanhe_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 0;
        int lda = 1;
        float a[1] = {0.0F};
        float work[1] = {0.0F};
        float result = slanhe_(&norm, &uplo, &n, a, &lda, work);
        ASSERT_EQ_FLT(result, 0.0F, 1.0e-6F, "quick return");
    }
}

static void test_slanhe_upper_distinct_norms(void) {
    TEST_SUITE("slanhe_ upper triangle norms");
    TEST_CASE("stored upper triangle defines a symmetric matrix and ignores lower garbage");
    {
        char max_norm = 'M';
        char one_norm = '1';
        char inf_norm = 'I';
        char fro_norm = 'F';
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        float a[4] = {1.0F, 99.0F, 2.0F, 4.0F};
        float work[2] = {0.0F, 0.0F};

        float max_value = slanhe_(&max_norm, &uplo, &n, a, &lda, work);
        float one_value = slanhe_(&one_norm, &uplo, &n, a, &lda, work);
        float inf_value = slanhe_(&inf_norm, &uplo, &n, a, &lda, work);
        float fro_value = slanhe_(&fro_norm, &uplo, &n, a, &lda, work);

        ASSERT_EQ_FLT(max_value, 4.0F, 1.0e-5F, "max norm");
        ASSERT_EQ_FLT(one_value, 6.0F, 1.0e-5F, "one norm");
        ASSERT_EQ_FLT(inf_value, 6.0F, 1.0e-5F, "infinity norm");
        ASSERT_EQ_FLT(fro_value, 5.0F, 1.0e-5F, "Frobenius norm");
    }
}

static void test_slanhe_lower_singleton(void) {
    TEST_SUITE("slanhe_ lower singleton");
    TEST_CASE("1x1 lower triangle uses the real diagonal entry");
    {
        char norm = 'O';
        char uplo = 'L';
        int n = 1;
        int lda = 1;
        float a[1] = {-6.0F};
        float work[1] = {0.0F};
        float result = slanhe_(&norm, &uplo, &n, a, &lda, work);
        ASSERT_EQ_FLT(result, 6.0F, 1.0e-5F, "singleton norm");
    }
}

int main(void) {
    test_slanhe_zero_size();
    test_slanhe_upper_distinct_norms();
    test_slanhe_lower_singleton();
    print_test_summary("slanhe_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
