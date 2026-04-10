/* Tests for zlanhs_ - norm of complex upper Hessenberg matrix */
#include "../test_common.h"
#include <math.h>

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern double zlanhs_(char *norm, int *n, double _Complex *a, int *lda, double *work);

static void test_zlanhs_zero_size(void) {
    TEST_SUITE("zlanhs_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        int n = 0;
        int lda = 1;
        double _Complex dummy = 0.0 + (0.0 * _Complex_I);
        double work[1] = {0.0};
        double result = zlanhs_(&norm, &n, &dummy, &lda, work);
        ASSERT_EQ_DBL(result, 0.0, 1.0e-12, "quick return");
    }
}

static void test_zlanhs_distinct_norms(void) {
    TEST_SUITE("zlanhs_ Hessenberg norms");
    TEST_CASE("M, 1, I, and F norms use complex magnitudes and Hessenberg structure");
    {
        char max_norm = 'M';
        char one_norm = 'o';
        char inf_norm = 'i';
        char fro_norm = 'F';
        int n = 3;
        int lda = 3;
        double _Complex a[9] = {3.0 + (4.0 * _Complex_I), 2.0 + (0.0 * _Complex_I),  0.0 + (0.0 * _Complex_I),
                                8.0 + (0.0 * _Complex_I), 5.0 + (12.0 * _Complex_I), 4.0 + (0.0 * _Complex_I),
                                1.0 + (0.0 * _Complex_I), 0.0 + (7.0 * _Complex_I),  6.0 + (0.0 * _Complex_I)};
        double work[3] = {0.0, 0.0, 0.0};

        double max_value = zlanhs_(&max_norm, &n, a, &lda, work);
        double one_value = zlanhs_(&one_norm, &n, a, &lda, work);
        double inf_value = zlanhs_(&inf_norm, &n, a, &lda, work);
        double fro_value = zlanhs_(&fro_norm, &n, a, &lda, work);

        ASSERT_EQ_DBL(max_value, 13.0, 1.0e-12, "max norm");
        ASSERT_EQ_DBL(one_value, 25.0, 1.0e-12, "one norm");
        ASSERT_EQ_DBL(inf_value, 22.0, 1.0e-12, "infinity norm");
        ASSERT_EQ_DBL(fro_value, sqrt(364.0), 1.0e-12, "Frobenius norm");
    }
}

static void test_zlanhs_singleton(void) {
    TEST_SUITE("zlanhs_ singleton");
    TEST_CASE("1x1 Hessenberg uses complex magnitude");
    {
        char norm = '1';
        int n = 1;
        int lda = 1;
        double _Complex a[1] = {3.0 + (4.0 * _Complex_I)};
        double work[1] = {0.0};
        double result = zlanhs_(&norm, &n, a, &lda, work);
        ASSERT_EQ_DBL(result, 5.0, 1.0e-12, "|3+4i| = 5");
    }
}

int main(void) {
    test_zlanhs_zero_size();
    test_zlanhs_distinct_norms();
    test_zlanhs_singleton();
    print_test_summary("zlanhs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
