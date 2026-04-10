/* Tests for clansb_ - norm of complex symmetric band matrix */
#include "../test_common.h"
#include <math.h>

extern float clansb_(char *norm, char *uplo, int *n, int *k, float _Complex *ab, int *ldab, float *work);

static void test_clansb_zero_size(void) {
    TEST_SUITE("clansb_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 0;
        int k = 0;
        int ldab = 1;
        float _Complex dummy = 0.0F + (0.0F * _Complex_I);
        float work[1] = {0.0F};
        float result = clansb_(&norm, &uplo, &n, &k, &dummy, &ldab, work);
        ASSERT_EQ_FLT(result, 0.0F, 1.0e-6F, "quick return");
    }
}

static void test_clansb_upper_distinct_norms(void) {
    TEST_SUITE("clansb_ upper band norms");
    TEST_CASE("M, 1, I, and F norms use complex magnitudes and upper band storage");
    {
        char max_norm = 'm';
        char one_norm = '1';
        char inf_norm = 'I';
        char fro_norm = 'F';
        char uplo = 'U';
        int n = 3;
        int k = 1;
        int ldab = 2;
        float _Complex ab[6] = {0.0F + (0.0F * _Complex_I),  3.0F + (4.0F * _Complex_I), 8.0F + (0.0F * _Complex_I),
                                5.0F + (12.0F * _Complex_I), 0.0F + (7.0F * _Complex_I), 6.0F + (0.0F * _Complex_I)};
        float work[3] = {0.0F, 0.0F, 0.0F};

        float max_value = clansb_(&max_norm, &uplo, &n, &k, ab, &ldab, work);
        float one_value = clansb_(&one_norm, &uplo, &n, &k, ab, &ldab, work);
        float inf_value = clansb_(&inf_norm, &uplo, &n, &k, ab, &ldab, work);
        float fro_value = clansb_(&fro_norm, &uplo, &n, &k, ab, &ldab, work);

        ASSERT_EQ_FLT(max_value, 13.0F, 1.0e-5F, "max norm");
        ASSERT_EQ_FLT(one_value, 28.0F, 1.0e-5F, "one norm");
        ASSERT_EQ_FLT(inf_value, 28.0F, 1.0e-5F, "infinity norm");
        ASSERT_EQ_FLT(fro_value, sqrtf(456.0F), 1.0e-5F, "Frobenius norm");
    }
}

static void test_clansb_lower_singleton(void) {
    TEST_SUITE("clansb_ lower singleton");
    TEST_CASE("k = 0 complex diagonal band uses complex magnitude");
    {
        char norm = 'O';
        char uplo = 'L';
        int n = 1;
        int k = 0;
        int ldab = 1;
        float _Complex ab[1] = {3.0F + (4.0F * _Complex_I)};
        float work[1] = {0.0F};
        float result = clansb_(&norm, &uplo, &n, &k, ab, &ldab, work);
        ASSERT_EQ_FLT(result, 5.0F, 1.0e-5F, "|3+4i| = 5");
    }
}

int main(void) {
    test_clansb_zero_size();
    test_clansb_upper_distinct_norms();
    test_clansb_lower_singleton();
    print_test_summary("clansb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
