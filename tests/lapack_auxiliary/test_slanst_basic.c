/* Tests for slanst_ - norm of real symmetric tridiagonal matrix */
#include "../test_common.h"
#include <math.h>

extern float slanst_(char *norm, int *n, float *d, float *e);

static void test_slanst_zero_size(void) {
    TEST_SUITE("slanst_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        int n = 0;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float result = slanst_(&norm, &n, d, e);
        ASSERT_EQ_FLT(result, 0.0F, 1.0e-6F, "quick return");
    }
}

static void test_slanst_distinct_norms(void) {
    TEST_SUITE("slanst_ distinct norms");
    TEST_CASE("M, 1, I, and F norms use symmetric tridiagonal structure");
    {
        char max_norm = 'm';
        char one_norm = '1';
        char inf_norm = 'I';
        char fro_norm = 'f';
        int n = 3;
        float d[3] = {1.0F, 5.0F, 2.0F};
        float e[2] = {3.0F, 4.0F};

        float max_value = slanst_(&max_norm, &n, d, e);
        float one_value = slanst_(&one_norm, &n, d, e);
        float inf_value = slanst_(&inf_norm, &n, d, e);
        float fro_value = slanst_(&fro_norm, &n, d, e);

        ASSERT_EQ_FLT(max_value, 5.0F, 1.0e-5F, "max norm");
        ASSERT_EQ_FLT(one_value, 12.0F, 1.0e-5F, "one norm");
        ASSERT_EQ_FLT(inf_value, 12.0F, 1.0e-5F, "infinity norm");
        ASSERT_EQ_FLT(fro_value, sqrtf(80.0F), 1.0e-5F, "Frobenius norm");
    }
}

static void test_slanst_singleton(void) {
    TEST_SUITE("slanst_ singleton");
    TEST_CASE("1x1 tridiagonal norm uses the diagonal entry");
    {
        char norm = 'O';
        int n = 1;
        float d[1] = {-6.0F};
        float e[1] = {0.0F};
        float result = slanst_(&norm, &n, d, e);
        ASSERT_EQ_FLT(result, 6.0F, 1.0e-5F, "|-6| = 6");
    }
}

int main(void) {
    test_slanst_zero_size();
    test_slanst_distinct_norms();
    test_slanst_singleton();
    print_test_summary("slanst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
