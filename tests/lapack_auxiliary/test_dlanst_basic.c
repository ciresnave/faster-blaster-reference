/* Tests for dlanst_ - norm of real symmetric tridiagonal matrix */
#include "../test_common.h"
#include <math.h>

extern double dlanst_(char *norm, int *n, double *d, double *e);

static void test_dlanst_zero_size(void) {
    TEST_SUITE("dlanst_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        int n = 0;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double result = dlanst_(&norm, &n, d, e);
        ASSERT_EQ_DBL(result, 0.0, 1.0e-12, "quick return");
    }
}

static void test_dlanst_distinct_norms(void) {
    TEST_SUITE("dlanst_ distinct norms");
    TEST_CASE("M, 1, I, and F norms use symmetric tridiagonal structure");
    {
        char max_norm = 'M';
        char one_norm = 'o';
        char inf_norm = 'i';
        char fro_norm = 'E';
        int n = 3;
        double d[3] = {1.0, 5.0, 2.0};
        double e[2] = {3.0, 4.0};

        double max_value = dlanst_(&max_norm, &n, d, e);
        double one_value = dlanst_(&one_norm, &n, d, e);
        double inf_value = dlanst_(&inf_norm, &n, d, e);
        double fro_value = dlanst_(&fro_norm, &n, d, e);

        ASSERT_EQ_DBL(max_value, 5.0, 1.0e-12, "max norm");
        ASSERT_EQ_DBL(one_value, 12.0, 1.0e-12, "one norm");
        ASSERT_EQ_DBL(inf_value, 12.0, 1.0e-12, "infinity norm");
        ASSERT_EQ_DBL(fro_value, sqrt(80.0), 1.0e-12, "Frobenius norm");
    }
}

static void test_dlanst_singleton(void) {
    TEST_SUITE("dlanst_ singleton");
    TEST_CASE("1x1 tridiagonal norm uses the diagonal entry");
    {
        char norm = '1';
        int n = 1;
        double d[1] = {-6.0};
        double e[1] = {0.0};
        double result = dlanst_(&norm, &n, d, e);
        ASSERT_EQ_DBL(result, 6.0, 1.0e-12, "|-6| = 6");
    }
}

int main(void) {
    test_dlanst_zero_size();
    test_dlanst_distinct_norms();
    test_dlanst_singleton();
    print_test_summary("dlanst_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
