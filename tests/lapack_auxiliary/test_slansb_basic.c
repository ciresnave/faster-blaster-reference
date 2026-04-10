/* Tests for slansb_ - norm of real symmetric band matrix */
#include "../test_common.h"
#include <math.h>

extern float slansb_(char *norm, char *uplo, int *n, int *k, float *ab, int *ldab, float *work);

static void test_slansb_zero_size(void) {
    TEST_SUITE("slansb_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        char uplo = 'U';
        int n = 0;
        int k = 0;
        int ldab = 1;
        float dummy = 0.0F;
        float work[1] = {0.0F};
        float result = slansb_(&norm, &uplo, &n, &k, &dummy, &ldab, work);
        ASSERT_EQ_FLT(result, 0.0F, 1.0e-6F, "quick return");
    }
}

static void test_slansb_upper_distinct_norms(void) {
    TEST_SUITE("slansb_ upper band norms");
    TEST_CASE("M, 1, I, and F norms respect upper symmetric band storage");
    {
        char max_norm = 'M';
        char one_norm = '1';
        char inf_norm = 'i';
        char fro_norm = 'F';
        char uplo = 'U';
        int n = 3;
        int k = 1;
        int ldab = 2;
        float ab[6] = {0.0F, 1.0F, 2.0F, 5.0F, 3.0F, 6.0F};
        float work[3] = {0.0F, 0.0F, 0.0F};

        float max_value = slansb_(&max_norm, &uplo, &n, &k, ab, &ldab, work);
        float one_value = slansb_(&one_norm, &uplo, &n, &k, ab, &ldab, work);
        float inf_value = slansb_(&inf_norm, &uplo, &n, &k, ab, &ldab, work);
        float fro_value = slansb_(&fro_norm, &uplo, &n, &k, ab, &ldab, work);

        ASSERT_EQ_FLT(max_value, 6.0F, 1.0e-5F, "max norm");
        ASSERT_EQ_FLT(one_value, 10.0F, 1.0e-5F, "one norm");
        ASSERT_EQ_FLT(inf_value, 10.0F, 1.0e-5F, "infinity norm");
        ASSERT_EQ_FLT(fro_value, sqrtf(88.0F), 1.0e-5F, "Frobenius norm");
    }
}

static void test_slansb_lower_singleton(void) {
    TEST_SUITE("slansb_ lower singleton");
    TEST_CASE("k = 0 diagonal band uses stored diagonal entry");
    {
        char norm = 'O';
        char uplo = 'L';
        int n = 1;
        int k = 0;
        int ldab = 1;
        float ab[1] = {-6.0F};
        float work[1] = {0.0F};
        float result = slansb_(&norm, &uplo, &n, &k, ab, &ldab, work);
        ASSERT_EQ_FLT(result, 6.0F, 1.0e-5F, "|-6| = 6");
    }
}

int main(void) {
    test_slansb_zero_size();
    test_slansb_upper_distinct_norms();
    test_slansb_lower_singleton();
    print_test_summary("slansb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
