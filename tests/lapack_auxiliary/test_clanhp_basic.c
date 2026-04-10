/* Tests for clanhp_ - norm of complex Hermitian packed matrix */
#include "../test_common.h"
#include <math.h>

extern float clanhp_(char *norm, char *uplo, int *n, float _Complex *ap, float *work);

static void test_clanhp_zero_size(void) {
    TEST_SUITE("clanhp_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 0;
        float _Complex dummy = 0.0F + (0.0F * _Complex_I);
        float work[1] = {0.0F};
        float result = clanhp_(&norm, &uplo, &n, &dummy, work);
        ASSERT_EQ_FLT(result, 0.0F, 1.0e-6F, "quick return");
    }
}

static void test_clanhp_upper_distinct_norms(void) {
    TEST_SUITE("clanhp_ upper packed norms");
    TEST_CASE("M, 1, I, and F norms use Hermitian packed storage and ignore diagonal imaginary parts");
    {
        char max_norm = 'm';
        char one_norm = '1';
        char inf_norm = 'I';
        char fro_norm = 'F';
        char uplo = 'U';
        int n = 2;
        float _Complex ap[3] = {3.0F + (4.0F * _Complex_I), 2.0F + (3.0F * _Complex_I), 4.0F - (1.0F * _Complex_I)};
        float work[2] = {0.0F, 0.0F};

        float max_value = clanhp_(&max_norm, &uplo, &n, ap, work);
        float one_value = clanhp_(&one_norm, &uplo, &n, ap, work);
        float inf_value = clanhp_(&inf_norm, &uplo, &n, ap, work);
        float fro_value = clanhp_(&fro_norm, &uplo, &n, ap, work);

        ASSERT_EQ_FLT(max_value, 4.0F, 1.0e-5F, "max norm");
        ASSERT_EQ_FLT(one_value, 4.0F + sqrtf(13.0F), 1.0e-5F, "one norm");
        ASSERT_EQ_FLT(inf_value, 4.0F + sqrtf(13.0F), 1.0e-5F, "infinity norm");
        ASSERT_EQ_FLT(fro_value, sqrtf(51.0F), 1.0e-5F, "Frobenius norm");
    }
}

static void test_clanhp_lower_singleton(void) {
    TEST_SUITE("clanhp_ lower singleton");
    TEST_CASE("1x1 Hermitian packed matrix uses only the real diagonal part");
    {
        char norm = 'O';
        char uplo = 'L';
        int n = 1;
        float _Complex ap[1] = {-6.0F + (8.0F * _Complex_I)};
        float work[1] = {0.0F};
        float result = clanhp_(&norm, &uplo, &n, ap, work);
        ASSERT_EQ_FLT(result, 6.0F, 1.0e-5F, "diagonal imaginary part ignored");
    }
}

int main(void) {
    test_clanhp_zero_size();
    test_clanhp_upper_distinct_norms();
    test_clanhp_lower_singleton();
    print_test_summary("clanhp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
