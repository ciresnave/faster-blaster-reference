/* Tests for zlansb_ - norm of complex symmetric band matrix */
#include "../test_common.h"
#include <math.h>

extern double zlansb_(char *norm, char *uplo, int *n, int *k, double _Complex *ab, int *ldab, double *work);

static void test_zlansb_zero_size(void) {
    TEST_SUITE("zlansb_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        char uplo = 'L';
        int n = 0;
        int k = 0;
        int ldab = 1;
        double _Complex dummy = 0.0 + (0.0 * _Complex_I);
        double work[1] = {0.0};
        double result = zlansb_(&norm, &uplo, &n, &k, &dummy, &ldab, work);
        ASSERT_EQ_DBL(result, 0.0, 1.0e-12, "quick return");
    }
}

static void test_zlansb_lower_distinct_norms(void) {
    TEST_SUITE("zlansb_ lower band norms");
    TEST_CASE("M, 1, I, and F norms use complex magnitudes and lower band storage");
    {
        char max_norm = 'M';
        char one_norm = 'o';
        char inf_norm = 'i';
        char fro_norm = 'e';
        char uplo = 'L';
        int n = 3;
        int k = 1;
        int ldab = 2;
        double _Complex ab[6] = {3.0 + (4.0 * _Complex_I), 8.0 + (0.0 * _Complex_I), 5.0 + (12.0 * _Complex_I),
                                 0.0 + (7.0 * _Complex_I), 6.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};
        double work[3] = {0.0, 0.0, 0.0};

        double max_value = zlansb_(&max_norm, &uplo, &n, &k, ab, &ldab, work);
        double one_value = zlansb_(&one_norm, &uplo, &n, &k, ab, &ldab, work);
        double inf_value = zlansb_(&inf_norm, &uplo, &n, &k, ab, &ldab, work);
        double fro_value = zlansb_(&fro_norm, &uplo, &n, &k, ab, &ldab, work);

        ASSERT_EQ_DBL(max_value, 13.0, 1.0e-12, "max norm");
        ASSERT_EQ_DBL(one_value, 28.0, 1.0e-12, "one norm");
        ASSERT_EQ_DBL(inf_value, 28.0, 1.0e-12, "infinity norm");
        ASSERT_EQ_DBL(fro_value, sqrt(456.0), 1.0e-12, "Frobenius norm");
    }
}

static void test_zlansb_upper_singleton(void) {
    TEST_SUITE("zlansb_ upper singleton");
    TEST_CASE("k = 0 complex diagonal band uses complex magnitude");
    {
        char norm = '1';
        char uplo = 'U';
        int n = 1;
        int k = 0;
        int ldab = 1;
        double _Complex ab[1] = {3.0 + (4.0 * _Complex_I)};
        double work[1] = {0.0};
        double result = zlansb_(&norm, &uplo, &n, &k, ab, &ldab, work);
        ASSERT_EQ_DBL(result, 5.0, 1.0e-12, "|3+4i| = 5");
    }
}

int main(void) {
    test_zlansb_zero_size();
    test_zlansb_lower_distinct_norms();
    test_zlansb_upper_singleton();
    print_test_summary("zlansb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
