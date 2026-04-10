/* Tests for zlangt_ - norm of complex general tridiagonal matrix */
#include "../test_common.h"
#include <math.h>

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern double zlangt_(char *norm, int *n, double _Complex *dl, double _Complex *d, double _Complex *du);

static void test_zlangt_zero_size(void) {
    TEST_SUITE("zlangt_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        int n = 0;
        double _Complex dummy = 0.0 + (0.0 * _Complex_I);
        double result = zlangt_(&norm, &n, &dummy, &dummy, &dummy);
        ASSERT_EQ_DBL(result, 0.0, 1.0e-12, "quick return");
    }
}

static void test_zlangt_distinct_norms(void) {
    TEST_SUITE("zlangt_ mixed tridiagonal norms");
    TEST_CASE("M, 1, I, and F norms use complex magnitudes and correct sums");
    {
        char max_norm = 'M';
        char one_norm = 'o';
        char inf_norm = 'I';
        char fro_norm = 'E';
        int n = 3;
        double _Complex dl[2] = {8.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I)};
        double _Complex d[3] = {2.0 + (0.0 * _Complex_I), 3.0 + (4.0 * _Complex_I), 4.0 + (0.0 * _Complex_I)};
        double _Complex du[2] = {5.0 + (0.0 * _Complex_I), 0.0 + (7.0 * _Complex_I)};

        double max_value = zlangt_(&max_norm, &n, dl, d, du);
        double one_value = zlangt_(&one_norm, &n, dl, d, du);
        double inf_value = zlangt_(&inf_norm, &n, dl, d, du);
        double fro_value = zlangt_(&fro_norm, &n, dl, d, du);

        ASSERT_EQ_DBL(max_value, 8.0, 1.0e-12, "max norm");
        ASSERT_EQ_DBL(one_value, 11.0, 1.0e-12, "one norm");
        ASSERT_EQ_DBL(inf_value, 20.0, 1.0e-12, "infinity norm");
        ASSERT_EQ_DBL(fro_value, sqrt(184.0), 1.0e-12, "Frobenius norm");
    }
}

static void test_zlangt_singleton(void) {
    TEST_SUITE("zlangt_ singleton");
    TEST_CASE("1x1 tridiagonal uses complex magnitude");
    {
        char norm = '1';
        int n = 1;
        double _Complex dl[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex d[1] = {3.0 + (4.0 * _Complex_I)};
        double _Complex du[1] = {0.0 + (0.0 * _Complex_I)};
        double result = zlangt_(&norm, &n, dl, d, du);
        ASSERT_EQ_DBL(result, 5.0, 1.0e-12, "|3+4i| = 5");
    }
}

int main(void) {
    test_zlangt_zero_size();
    test_zlangt_distinct_norms();
    test_zlangt_singleton();
    print_test_summary("zlangt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
