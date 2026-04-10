/* Tests for slanhs_ - norm of real upper Hessenberg matrix */
#include "../test_common.h"
#include <math.h>

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern float slanhs_(const char *norm, int *n, float *a, int *lda, float *work);

static void test_slanhs_zero_size(void) {
    TEST_SUITE("slanhs_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        int n = 0;
        int lda = 1;
        float dummy = 0.0F;
        float work[1] = {0.0F};
        float result = slanhs_(&norm, &n, &dummy, &lda, work);
        ASSERT_EQ_FLT(result, 0.0F, 1.0e-6F, "quick return");
    }
}

static void test_slanhs_distinct_norms(void) {
    TEST_SUITE("slanhs_ Hessenberg norms");
    TEST_CASE("M, 1, I, and F norms respect Hessenberg structure");
    {
        char max_norm = 'm';
        char one_norm = '1';
        char inf_norm = 'I';
        char fro_norm = 'E';
        int n = 3;
        int lda = 3;
        float a[9] = {1.0F, 2.0F, 0.0F, 4.0F, 5.0F, 3.0F, 7.0F, 8.0F, 6.0F};
        float work[3] = {0.0F, 0.0F, 0.0F};

        float max_value = slanhs_(&max_norm, &n, a, &lda, work);
        float one_value = slanhs_(&one_norm, &n, a, &lda, work);
        float inf_value = slanhs_(&inf_norm, &n, a, &lda, work);
        float fro_value = slanhs_(&fro_norm, &n, a, &lda, work);

        ASSERT_EQ_FLT(max_value, 8.0F, 1.0e-5F, "max norm");
        ASSERT_EQ_FLT(one_value, 21.0F, 1.0e-5F, "one norm");
        ASSERT_EQ_FLT(inf_value, 15.0F, 1.0e-5F, "infinity norm");
        ASSERT_EQ_FLT(fro_value, sqrtf(204.0F), 1.0e-5F, "Frobenius norm");
    }
}

static void test_slanhs_singleton(void) {
    TEST_SUITE("slanhs_ singleton");
    TEST_CASE("1x1 Hessenberg uses absolute value");
    {
        char norm = 'O';
        int n = 1;
        int lda = 1;
        float a[1] = {-6.0F};
        float work[1] = {0.0F};
        float result = slanhs_(&norm, &n, a, &lda, work);
        ASSERT_EQ_FLT(result, 6.0F, 1.0e-5F, "|-6| = 6");
    }
}

int main(void) {
    test_slanhs_zero_size();
    test_slanhs_distinct_norms();
    test_slanhs_singleton();
    print_test_summary("slanhs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
