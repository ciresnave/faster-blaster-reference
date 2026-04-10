/* Tests for slansp_ - norm of real symmetric packed matrix */
#include "../test_common.h"
#include <math.h>

extern float slansp_(char *norm, char *uplo, int *n, float *ap, float *work);

static void test_slansp_zero_size(void) {
    TEST_SUITE("slansp_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 0;
        float dummy = 0.0F;
        float work[1] = {0.0F};
        float result = slansp_(&norm, &uplo, &n, &dummy, work);
        ASSERT_EQ_FLT(result, 0.0F, 1.0e-6F, "quick return");
    }
}

static void test_slansp_upper_distinct_norms(void) {
    TEST_SUITE("slansp_ upper packed norms");
    TEST_CASE("M, 1, I, and F norms respect upper packed storage");
    {
        char max_norm = 'M';
        char one_norm = '1';
        char inf_norm = 'i';
        char fro_norm = 'F';
        char uplo = 'U';
        int n = 3;
        float ap[6] = {1.0F, 2.0F, 5.0F, 0.0F, 3.0F, 6.0F};
        float work[3] = {0.0F, 0.0F, 0.0F};

        float max_value = slansp_(&max_norm, &uplo, &n, ap, work);
        float one_value = slansp_(&one_norm, &uplo, &n, ap, work);
        float inf_value = slansp_(&inf_norm, &uplo, &n, ap, work);
        float fro_value = slansp_(&fro_norm, &uplo, &n, ap, work);

        ASSERT_EQ_FLT(max_value, 6.0F, 1.0e-5F, "max norm");
        ASSERT_EQ_FLT(one_value, 10.0F, 1.0e-5F, "one norm");
        ASSERT_EQ_FLT(inf_value, 10.0F, 1.0e-5F, "infinity norm");
        ASSERT_EQ_FLT(fro_value, sqrtf(88.0F), 1.0e-5F, "Frobenius norm");
    }
}

static void test_slansp_lower_singleton(void) {
    TEST_SUITE("slansp_ lower singleton");
    TEST_CASE("1x1 packed matrix uses absolute diagonal value");
    {
        char norm = 'O';
        char uplo = 'L';
        int n = 1;
        float ap[1] = {-6.0F};
        float work[1] = {0.0F};
        float result = slansp_(&norm, &uplo, &n, ap, work);
        ASSERT_EQ_FLT(result, 6.0F, 1.0e-5F, "|-6| = 6");
    }
}

int main(void) {
    test_slansp_zero_size();
    test_slansp_upper_distinct_norms();
    test_slansp_lower_singleton();
    print_test_summary("slansp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
