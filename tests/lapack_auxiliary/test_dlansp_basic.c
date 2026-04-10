/* Tests for dlansp_ - norm of real symmetric packed matrix */
#include "../test_common.h"
#include <math.h>

extern double dlansp_(char *norm, char *uplo, int *n, double *ap, double *work);

static void test_dlansp_zero_size(void) {
    TEST_SUITE("dlansp_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        char uplo = 'L';
        int n = 0;
        double dummy = 0.0;
        double work[1] = {0.0};
        double result = dlansp_(&norm, &uplo, &n, &dummy, work);
        ASSERT_EQ_DBL(result, 0.0, 1.0e-12, "quick return");
    }
}

static void test_dlansp_lower_distinct_norms(void) {
    TEST_SUITE("dlansp_ lower packed norms");
    TEST_CASE("M, 1, I, and F norms respect lower packed storage");
    {
        char max_norm = 'm';
        char one_norm = 'O';
        char inf_norm = 'I';
        char fro_norm = 'e';
        char uplo = 'L';
        int n = 3;
        double ap[6] = {1.0, 2.0, 0.0, 5.0, 3.0, 6.0};
        double work[3] = {0.0, 0.0, 0.0};

        double max_value = dlansp_(&max_norm, &uplo, &n, ap, work);
        double one_value = dlansp_(&one_norm, &uplo, &n, ap, work);
        double inf_value = dlansp_(&inf_norm, &uplo, &n, ap, work);
        double fro_value = dlansp_(&fro_norm, &uplo, &n, ap, work);

        ASSERT_EQ_DBL(max_value, 6.0, 1.0e-12, "max norm");
        ASSERT_EQ_DBL(one_value, 10.0, 1.0e-12, "one norm");
        ASSERT_EQ_DBL(inf_value, 10.0, 1.0e-12, "infinity norm");
        ASSERT_EQ_DBL(fro_value, sqrt(88.0), 1.0e-12, "Frobenius norm");
    }
}

static void test_dlansp_upper_singleton(void) {
    TEST_SUITE("dlansp_ upper singleton");
    TEST_CASE("1x1 packed matrix uses absolute diagonal value");
    {
        char norm = '1';
        char uplo = 'U';
        int n = 1;
        double ap[1] = {-6.0};
        double work[1] = {0.0};
        double result = dlansp_(&norm, &uplo, &n, ap, work);
        ASSERT_EQ_DBL(result, 6.0, 1.0e-12, "|-6| = 6");
    }
}

int main(void) {
    test_dlansp_zero_size();
    test_dlansp_lower_distinct_norms();
    test_dlansp_upper_singleton();
    print_test_summary("dlansp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
