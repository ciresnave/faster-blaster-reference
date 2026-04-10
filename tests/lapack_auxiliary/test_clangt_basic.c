/* Tests for clangt_ - norm of complex general tridiagonal matrix */
#include "../test_common.h"
#include <math.h>

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern float clangt_(char *norm, int *n, float _Complex *dl,
                     float _Complex *d, float _Complex *du);

static void test_clangt_zero_size(void) {
    TEST_SUITE("clangt_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        int n = 0;
        float _Complex dummy = 0.0F + (0.0F * _Complex_I);
        float result = clangt_(&norm, &n, &dummy, &dummy, &dummy);
        ASSERT_EQ_FLT(result, 0.0F, 1.0e-6F, "quick return");
    }
}

static void test_clangt_distinct_norms(void) {
    TEST_SUITE("clangt_ mixed tridiagonal norms");
    TEST_CASE("M, 1, I, and F norms use complex magnitudes and correct sums");
    {
        char max_norm = 'm';
        char one_norm = '1';
        char inf_norm = 'i';
        char fro_norm = 'f';
        int n = 3;
        float _Complex dl[2] = {8.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I)};
        float _Complex d[3] = {2.0F + (0.0F * _Complex_I), 3.0F + (4.0F * _Complex_I), 4.0F + (0.0F * _Complex_I)};
        float _Complex du[2] = {5.0F + (0.0F * _Complex_I), 0.0F + (7.0F * _Complex_I)};

        float max_value = clangt_(&max_norm, &n, dl, d, du);
        float one_value = clangt_(&one_norm, &n, dl, d, du);
        float inf_value = clangt_(&inf_norm, &n, dl, d, du);
        float fro_value = clangt_(&fro_norm, &n, dl, d, du);

        ASSERT_EQ_FLT(max_value, 8.0F, 1.0e-5F, "max norm");
        ASSERT_EQ_FLT(one_value, 11.0F, 1.0e-5F, "one norm");
        ASSERT_EQ_FLT(inf_value, 20.0F, 1.0e-5F, "infinity norm");
        ASSERT_EQ_FLT(fro_value, sqrtf(184.0F), 1.0e-5F, "Frobenius norm");
    }
}

static void test_clangt_singleton(void) {
    TEST_SUITE("clangt_ singleton");
    TEST_CASE("1x1 tridiagonal uses complex magnitude");
    {
        char norm = 'O';
        int n = 1;
        float _Complex dl[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex d[1] = {3.0F + (4.0F * _Complex_I)};
        float _Complex du[1] = {0.0F + (0.0F * _Complex_I)};
        float result = clangt_(&norm, &n, dl, d, du);
        ASSERT_EQ_FLT(result, 5.0F, 1.0e-5F, "|3+4i| = 5");
    }
}

int main(void) {
    test_clangt_zero_size();
    test_clangt_distinct_norms();
    test_clangt_singleton();
    print_test_summary("clangt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}