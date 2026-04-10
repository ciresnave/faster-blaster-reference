/* Tests for dlanhs_ - norm of real upper Hessenberg matrix */
#include "../test_common.h"
#include <math.h>

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern double dlanhs_(const char *norm, int *n, double *a, int *lda, double *work);

static void test_dlanhs_zero_size(void) {
    TEST_SUITE("dlanhs_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        int n = 0;
        int lda = 1;
        double dummy = 0.0;
        double work[1] = {0.0};
        double result = dlanhs_(&norm, &n, &dummy, &lda, work);
        ASSERT_EQ_DBL(result, 0.0, 1.0e-12, "quick return");
    }
}

static void test_dlanhs_distinct_norms(void) {
    TEST_SUITE("dlanhs_ Hessenberg norms");
    TEST_CASE("M, 1, I, and F norms respect Hessenberg structure");
    {
        char max_norm = 'M';
        char one_norm = 'O';
        char inf_norm = 'i';
        char fro_norm = 'f';
        int n = 3;
        int lda = 3;
        double a[9] = {1.0, 2.0, 0.0, 4.0, 5.0, 3.0, 7.0, 8.0, 6.0};
        double work[3] = {0.0, 0.0, 0.0};

        double max_value = dlanhs_(&max_norm, &n, a, &lda, work);
        double one_value = dlanhs_(&one_norm, &n, a, &lda, work);
        double inf_value = dlanhs_(&inf_norm, &n, a, &lda, work);
        double fro_value = dlanhs_(&fro_norm, &n, a, &lda, work);

        ASSERT_EQ_DBL(max_value, 8.0, 1.0e-12, "max norm");
        ASSERT_EQ_DBL(one_value, 21.0, 1.0e-12, "one norm");
        ASSERT_EQ_DBL(inf_value, 15.0, 1.0e-12, "infinity norm");
        ASSERT_EQ_DBL(fro_value, sqrt(204.0), 1.0e-12, "Frobenius norm");
    }
}

static void test_dlanhs_singleton(void) {
    TEST_SUITE("dlanhs_ singleton");
    TEST_CASE("1x1 Hessenberg uses absolute value");
    {
        char norm = '1';
        int n = 1;
        int lda = 1;
        double a[1] = {-6.0};
        double work[1] = {0.0};
        double result = dlanhs_(&norm, &n, a, &lda, work);
        ASSERT_EQ_DBL(result, 6.0, 1.0e-12, "|-6| = 6");
    }
}

int main(void) {
    test_dlanhs_zero_size();
    test_dlanhs_distinct_norms();
    test_dlanhs_singleton();
    print_test_summary("dlanhs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
