/* Tests for dlansb_ - norm of real symmetric band matrix */
#include "../test_common.h"
#include <math.h>

extern double dlansb_(char *norm, char *uplo, int *n, int *k, double *ab, int *ldab, double *work);

static void test_dlansb_zero_size(void) {
    TEST_SUITE("dlansb_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        char uplo = 'L';
        int n = 0;
        int k = 0;
        int ldab = 1;
        double dummy = 0.0;
        double work[1] = {0.0};
        double result = dlansb_(&norm, &uplo, &n, &k, &dummy, &ldab, work);
        ASSERT_EQ_DBL(result, 0.0, 1.0e-12, "quick return");
    }
}

static void test_dlansb_lower_distinct_norms(void) {
    TEST_SUITE("dlansb_ lower band norms");
    TEST_CASE("M, 1, I, and F norms respect lower symmetric band storage");
    {
        char max_norm = 'm';
        char one_norm = 'O';
        char inf_norm = 'I';
        char fro_norm = 'e';
        char uplo = 'L';
        int n = 3;
        int k = 1;
        int ldab = 2;
        double ab[6] = {1.0, 2.0, 5.0, 3.0, 6.0, 0.0};
        double work[3] = {0.0, 0.0, 0.0};

        double max_value = dlansb_(&max_norm, &uplo, &n, &k, ab, &ldab, work);
        double one_value = dlansb_(&one_norm, &uplo, &n, &k, ab, &ldab, work);
        double inf_value = dlansb_(&inf_norm, &uplo, &n, &k, ab, &ldab, work);
        double fro_value = dlansb_(&fro_norm, &uplo, &n, &k, ab, &ldab, work);

        ASSERT_EQ_DBL(max_value, 6.0, 1.0e-12, "max norm");
        ASSERT_EQ_DBL(one_value, 10.0, 1.0e-12, "one norm");
        ASSERT_EQ_DBL(inf_value, 10.0, 1.0e-12, "infinity norm");
        ASSERT_EQ_DBL(fro_value, sqrt(88.0), 1.0e-12, "Frobenius norm");
    }
}

static void test_dlansb_upper_singleton(void) {
    TEST_SUITE("dlansb_ upper singleton");
    TEST_CASE("k = 0 diagonal band uses stored diagonal entry");
    {
        char norm = '1';
        char uplo = 'U';
        int n = 1;
        int k = 0;
        int ldab = 1;
        double ab[1] = {-6.0};
        double work[1] = {0.0};
        double result = dlansb_(&norm, &uplo, &n, &k, ab, &ldab, work);
        ASSERT_EQ_DBL(result, 6.0, 1.0e-12, "|-6| = 6");
    }
}

int main(void) {
    test_dlansb_zero_size();
    test_dlansb_lower_distinct_norms();
    test_dlansb_upper_singleton();
    print_test_summary("dlansb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
