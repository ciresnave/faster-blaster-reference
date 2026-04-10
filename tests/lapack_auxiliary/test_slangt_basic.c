/* Tests for slangt_ - norm of real general tridiagonal matrix */
#include "../test_common.h"
#include <math.h>

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern float slangt_(char *norm, int *n, float *dl, float *d, float *du);

static void test_slangt_zero_size(void) {
    TEST_SUITE("slangt_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        int n = 0;
        float dummy = 0.0F;
        float result = slangt_(&norm, &n, &dummy, &dummy, &dummy);
        ASSERT_EQ_FLT(result, 0.0F, 1.0e-6F, "quick return");
    }
}

static void test_slangt_distinct_norms(void) {
    TEST_SUITE("slangt_ mixed tridiagonal norms");
    TEST_CASE("M, 1, I, and F norms use correct tridiagonal sums");
    {
        char max_norm = 'M';
        char one_norm = 'o';
        char inf_norm = 'I';
        char fro_norm = 'E';
        int n = 3;
        float dl[2] = {8.0F, 1.0F};
        float d[3] = {2.0F, 3.0F, 4.0F};
        float du[2] = {5.0F, 7.0F};

        float max_value = slangt_(&max_norm, &n, dl, d, du);
        float one_value = slangt_(&one_norm, &n, dl, d, du);
        float inf_value = slangt_(&inf_norm, &n, dl, d, du);
        float fro_value = slangt_(&fro_norm, &n, dl, d, du);

        ASSERT_EQ_FLT(max_value, 8.0F, 1.0e-5F, "max norm");
        ASSERT_EQ_FLT(one_value, 11.0F, 1.0e-5F, "one norm");
        ASSERT_EQ_FLT(inf_value, 18.0F, 1.0e-5F, "infinity norm");
        ASSERT_EQ_FLT(fro_value, sqrtf(168.0F), 1.0e-5F, "Frobenius norm");
    }
}

static void test_slangt_singleton(void) {
    TEST_SUITE("slangt_ singleton");
    TEST_CASE("1x1 tridiagonal uses the diagonal element");
    {
        char norm = '1';
        int n = 1;
        float dl[1] = {0.0F};
        float d[1] = {-6.0F};
        float du[1] = {0.0F};
        float result = slangt_(&norm, &n, dl, d, du);
        ASSERT_EQ_FLT(result, 6.0F, 1.0e-5F, "singleton norm");
    }
}

int main(void) {
    test_slangt_zero_size();
    test_slangt_distinct_norms();
    test_slangt_singleton();
    print_test_summary("slangt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
