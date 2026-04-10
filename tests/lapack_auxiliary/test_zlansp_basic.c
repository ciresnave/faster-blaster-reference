/* Tests for zlansp_ - norm of complex symmetric packed matrix */
#include "../test_common.h"
#include <math.h>

extern double zlansp_(char *norm, char *uplo, int *n, double _Complex *ap, double *work);

static void test_zlansp_zero_size(void) {
    TEST_SUITE("zlansp_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        char uplo = 'L';
        int n = 0;
        double _Complex dummy = 0.0 + (0.0 * _Complex_I);
        double work[1] = {0.0};
        double result = zlansp_(&norm, &uplo, &n, &dummy, work);
        ASSERT_EQ_DBL(result, 0.0, 1.0e-12, "quick return");
    }
}

static void test_zlansp_lower_distinct_norms(void) {
    TEST_SUITE("zlansp_ lower packed norms");
    TEST_CASE("M, 1, I, and F norms use complex magnitudes and lower packed storage");
    {
        char max_norm = 'M';
        char one_norm = 'o';
        char inf_norm = 'i';
        char fro_norm = 'e';
        char uplo = 'L';
        int n = 3;
        double _Complex ap[6] = {3.0 + (4.0 * _Complex_I),  8.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                 5.0 + (12.0 * _Complex_I), 0.0 + (7.0 * _Complex_I), 6.0 + (0.0 * _Complex_I)};
        double work[3] = {0.0, 0.0, 0.0};

        double max_value = zlansp_(&max_norm, &uplo, &n, ap, work);
        double one_value = zlansp_(&one_norm, &uplo, &n, ap, work);
        double inf_value = zlansp_(&inf_norm, &uplo, &n, ap, work);
        double fro_value = zlansp_(&fro_norm, &uplo, &n, ap, work);

        ASSERT_EQ_DBL(max_value, 13.0, 1.0e-12, "max norm");
        ASSERT_EQ_DBL(one_value, 28.0, 1.0e-12, "one norm");
        ASSERT_EQ_DBL(inf_value, 28.0, 1.0e-12, "infinity norm");
        ASSERT_EQ_DBL(fro_value, sqrt(456.0), 1.0e-12, "Frobenius norm");
    }
}

static void test_zlansp_upper_singleton(void) {
    TEST_SUITE("zlansp_ upper singleton");
    TEST_CASE("1x1 packed matrix uses complex magnitude");
    {
        char norm = '1';
        char uplo = 'U';
        int n = 1;
        double _Complex ap[1] = {3.0 + (4.0 * _Complex_I)};
        double work[1] = {0.0};
        double result = zlansp_(&norm, &uplo, &n, ap, work);
        ASSERT_EQ_DBL(result, 5.0, 1.0e-12, "|3+4i| = 5");
    }
}

int main(void) {
    test_zlansp_zero_size();
    test_zlansp_lower_distinct_norms();
    test_zlansp_upper_singleton();
    print_test_summary("zlansp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
