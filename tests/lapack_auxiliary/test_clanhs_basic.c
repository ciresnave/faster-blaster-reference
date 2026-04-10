/* Tests for clanhs_ - norm of complex upper Hessenberg matrix */
#include "../test_common.h"
#include <math.h>

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern float clanhs_(char *norm, int *n, float _Complex *a, int *lda, float *work);

static void test_clanhs_zero_size(void) {
    TEST_SUITE("clanhs_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        int n = 0;
        int lda = 1;
        float _Complex dummy = 0.0F + (0.0F * _Complex_I);
        float work[1] = {0.0F};
        float result = clanhs_(&norm, &n, &dummy, &lda, work);
        ASSERT_EQ_FLT(result, 0.0F, 1.0e-6F, "quick return");
    }
}

static void test_clanhs_distinct_norms(void) {
    TEST_SUITE("clanhs_ Hessenberg norms");
    TEST_CASE("M, 1, I, and F norms use complex magnitudes and Hessenberg structure");
    {
        char max_norm = 'm';
        char one_norm = '1';
        char inf_norm = 'I';
        char fro_norm = 'E';
        int n = 3;
        int lda = 3;
        float _Complex a[9] = {3.0F + (4.0F * _Complex_I), 2.0F + (0.0F * _Complex_I),  0.0F + (0.0F * _Complex_I),
                               8.0F + (0.0F * _Complex_I), 5.0F + (12.0F * _Complex_I), 4.0F + (0.0F * _Complex_I),
                               1.0F + (0.0F * _Complex_I), 0.0F + (7.0F * _Complex_I),  6.0F + (0.0F * _Complex_I)};
        float work[3] = {0.0F, 0.0F, 0.0F};

        float max_value = clanhs_(&max_norm, &n, a, &lda, work);
        float one_value = clanhs_(&one_norm, &n, a, &lda, work);
        float inf_value = clanhs_(&inf_norm, &n, a, &lda, work);
        float fro_value = clanhs_(&fro_norm, &n, a, &lda, work);

        ASSERT_EQ_FLT(max_value, 13.0F, 1.0e-5F, "max norm");
        ASSERT_EQ_FLT(one_value, 25.0F, 1.0e-5F, "one norm");
        ASSERT_EQ_FLT(inf_value, 22.0F, 1.0e-5F, "infinity norm");
        ASSERT_EQ_FLT(fro_value, sqrtf(364.0F), 1.0e-5F, "Frobenius norm");
    }
}

static void test_clanhs_singleton(void) {
    TEST_SUITE("clanhs_ singleton");
    TEST_CASE("1x1 Hessenberg uses complex magnitude");
    {
        char norm = 'O';
        int n = 1;
        int lda = 1;
        float _Complex a[1] = {3.0F + (4.0F * _Complex_I)};
        float work[1] = {0.0F};
        float result = clanhs_(&norm, &n, a, &lda, work);
        ASSERT_EQ_FLT(result, 5.0F, 1.0e-5F, "|3+4i| = 5");
    }
}

int main(void) {
    test_clanhs_zero_size();
    test_clanhs_distinct_norms();
    test_clanhs_singleton();
    print_test_summary("clanhs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
