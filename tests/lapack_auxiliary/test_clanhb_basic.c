/* Tests for clanhb_ - norm of complex Hermitian band matrix */
#include "../test_common.h"
#include <math.h>

extern float clanhb_(char *norm, char *uplo, int *n, int *k, float _Complex *ab, int *ldab, float *work);

static void test_clanhb_zero_size(void) {
    TEST_SUITE("clanhb_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 0;
        int k = 0;
        int ldab = 1;
        float _Complex ab[1] = {0.0F + (0.0F * _Complex_I)};
        float work[1] = {0.0F};
        float result = clanhb_(&norm, &uplo, &n, &k, ab, &ldab, work);
        ASSERT_EQ_FLT(result, 0.0F, 1.0e-6F, "quick return");
    }
}

static void test_clanhb_upper_distinct_norms(void) {
    TEST_SUITE("clanhb_ upper band norms");
    TEST_CASE("stored upper band defines a Hermitian matrix and ignores diagonal imaginary parts");
    {
        char max_norm = 'M';
        char one_norm = '1';
        char inf_norm = 'I';
        char fro_norm = 'F';
        char uplo = 'U';
        int n = 2;
        int k = 1;
        int ldab = 2;
        float _Complex ab[4] = {91.0F + (17.0F * _Complex_I), 3.0F + (4.0F * _Complex_I), 2.0F + (3.0F * _Complex_I),
                                4.0F - (1.0F * _Complex_I)};
        float work[2] = {0.0F, 0.0F};

        float max_value = clanhb_(&max_norm, &uplo, &n, &k, ab, &ldab, work);
        float one_value = clanhb_(&one_norm, &uplo, &n, &k, ab, &ldab, work);
        float inf_value = clanhb_(&inf_norm, &uplo, &n, &k, ab, &ldab, work);
        float fro_value = clanhb_(&fro_norm, &uplo, &n, &k, ab, &ldab, work);

        ASSERT_EQ_FLT(max_value, 4.0F, 1.0e-5F, "max norm");
        ASSERT_EQ_FLT(one_value, 4.0F + sqrtf(13.0F), 1.0e-5F, "one norm");
        ASSERT_EQ_FLT(inf_value, 4.0F + sqrtf(13.0F), 1.0e-5F, "infinity norm");
        ASSERT_EQ_FLT(fro_value, sqrtf(51.0F), 1.0e-5F, "Frobenius norm");
    }
}

static void test_clanhb_lower_singleton(void) {
    TEST_SUITE("clanhb_ lower singleton");
    TEST_CASE("1x1 Hermitian band matrix uses only the real diagonal part");
    {
        char norm = 'O';
        char uplo = 'L';
        int n = 1;
        int k = 0;
        int ldab = 1;
        float _Complex ab[1] = {-6.0F + (8.0F * _Complex_I)};
        float work[1] = {0.0F};
        float result = clanhb_(&norm, &uplo, &n, &k, ab, &ldab, work);
        ASSERT_EQ_FLT(result, 6.0F, 1.0e-5F, "diagonal imaginary part ignored");
    }
}

int main(void) {
    test_clanhb_zero_size();
    test_clanhb_upper_distinct_norms();
    test_clanhb_lower_singleton();
    print_test_summary("clanhb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
