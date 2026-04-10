/* Tests for dlangt_ - norm of real general tridiagonal matrix */
#include "../test_common.h"
#include <math.h>

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern double dlangt_(char *norm, int *n, double *dl, double *d, double *du);

static void test_dlangt_zero_size(void) {
    TEST_SUITE("dlangt_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        int n = 0;
        double dummy = 0.0;
        double result = dlangt_(&norm, &n, &dummy, &dummy, &dummy);
        ASSERT_EQ_DBL(result, 0.0, 1.0e-12, "quick return");
    }
}

static void test_dlangt_distinct_norms(void) {
    TEST_SUITE("dlangt_ mixed tridiagonal norms");
    TEST_CASE("M, 1, I, and F norms use correct tridiagonal sums");
    {
        char max_norm = 'm';
        char one_norm = 'O';
        char inf_norm = 'i';
        char fro_norm = 'F';
        int n = 3;
        double dl[2] = {8.0, 1.0};
        double d[3] = {2.0, 3.0, 4.0};
        double du[2] = {5.0, 7.0};

        double max_value = dlangt_(&max_norm, &n, dl, d, du);
        double one_value = dlangt_(&one_norm, &n, dl, d, du);
        double inf_value = dlangt_(&inf_norm, &n, dl, d, du);
        double fro_value = dlangt_(&fro_norm, &n, dl, d, du);

        ASSERT_EQ_DBL(max_value, 8.0, 1.0e-12, "max norm");
        ASSERT_EQ_DBL(one_value, 11.0, 1.0e-12, "one norm");
        ASSERT_EQ_DBL(inf_value, 18.0, 1.0e-12, "infinity norm");
        ASSERT_EQ_DBL(fro_value, sqrt(168.0), 1.0e-12, "Frobenius norm");
    }
}

static void test_dlangt_singleton(void) {
    TEST_SUITE("dlangt_ singleton");
    TEST_CASE("1x1 tridiagonal uses the diagonal element");
    {
        char norm = '1';
        int n = 1;
        double dl[1] = {0.0};
        double d[1] = {-6.0};
        double du[1] = {0.0};
        double result = dlangt_(&norm, &n, dl, d, du);
        ASSERT_EQ_DBL(result, 6.0, 1.0e-12, "singleton norm");
    }
}

int main(void) {
    test_dlangt_zero_size();
    test_dlangt_distinct_norms();
    test_dlangt_singleton();
    print_test_summary("dlangt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
