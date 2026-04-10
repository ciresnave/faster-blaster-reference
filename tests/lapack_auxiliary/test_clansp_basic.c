/* Tests for clansp_ - norm of complex symmetric packed matrix */
#include "../test_common.h"
#include <math.h>

extern float clansp_(char *norm, char *uplo, int *n, float _Complex *ap, float *work);

static void test_clansp_zero_size(void) {
    TEST_SUITE("clansp_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 0;
        float _Complex dummy = 0.0F + (0.0F * _Complex_I);
        float work[1] = {0.0F};
        float result = clansp_(&norm, &uplo, &n, &dummy, work);
        ASSERT_EQ_FLT(result, 0.0F, 1.0e-6F, "quick return");
    }
}

static void test_clansp_upper_distinct_norms(void) {
    TEST_SUITE("clansp_ upper packed norms");
    TEST_CASE("M, 1, I, and F norms use complex magnitudes and upper packed storage");
    {
        char max_norm = 'm';
        char one_norm = '1';
        char inf_norm = 'I';
        char fro_norm = 'F';
        char uplo = 'U';
        int n = 3;
        float _Complex ap[6] = {3.0F + (4.0F * _Complex_I), 8.0F + (0.0F * _Complex_I), 5.0F + (12.0F * _Complex_I),
                                0.0F + (0.0F * _Complex_I), 0.0F + (7.0F * _Complex_I), 6.0F + (0.0F * _Complex_I)};
        float work[3] = {0.0F, 0.0F, 0.0F};

        float max_value = clansp_(&max_norm, &uplo, &n, ap, work);
        float one_value = clansp_(&one_norm, &uplo, &n, ap, work);
        float inf_value = clansp_(&inf_norm, &uplo, &n, ap, work);
        float fro_value = clansp_(&fro_norm, &uplo, &n, ap, work);

        ASSERT_EQ_FLT(max_value, 13.0F, 1.0e-5F, "max norm");
        ASSERT_EQ_FLT(one_value, 28.0F, 1.0e-5F, "one norm");
        ASSERT_EQ_FLT(inf_value, 28.0F, 1.0e-5F, "infinity norm");
        ASSERT_EQ_FLT(fro_value, sqrtf(456.0F), 1.0e-5F, "Frobenius norm");
    }
}

static void test_clansp_lower_singleton(void) {
    TEST_SUITE("clansp_ lower singleton");
    TEST_CASE("1x1 packed matrix uses complex magnitude");
    {
        char norm = 'O';
        char uplo = 'L';
        int n = 1;
        float _Complex ap[1] = {3.0F + (4.0F * _Complex_I)};
        float work[1] = {0.0F};
        float result = clansp_(&norm, &uplo, &n, ap, work);
        ASSERT_EQ_FLT(result, 5.0F, 1.0e-5F, "|3+4i| = 5");
    }
}

int main(void) {
    test_clansp_zero_size();
    test_clansp_upper_distinct_norms();
    test_clansp_lower_singleton();
    print_test_summary("clansp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
