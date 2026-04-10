/* Tests for zlanhp_ - norm of complex Hermitian packed matrix */
#include "../test_common.h"
#include <math.h>

extern double zlanhp_(char *norm, char *uplo, int *n, double _Complex *ap, double *work);

static void test_zlanhp_zero_size(void) {
    TEST_SUITE("zlanhp_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        char uplo = 'L';
        int n = 0;
        double _Complex dummy = 0.0 + (0.0 * _Complex_I);
        double work[1] = {0.0};
        double result = zlanhp_(&norm, &uplo, &n, &dummy, work);
        ASSERT_EQ_DBL(result, 0.0, 1.0e-12, "quick return");
    }
}

static void test_zlanhp_lower_distinct_norms(void) {
    TEST_SUITE("zlanhp_ lower packed norms");
    TEST_CASE("M, 1, I, and F norms use Hermitian packed storage and ignore diagonal imaginary parts");
    {
        char max_norm = 'M';
        char one_norm = 'o';
        char inf_norm = 'i';
        char fro_norm = 'e';
        char uplo = 'L';
        int n = 2;
        double _Complex ap[3] = {3.0 + (4.0 * _Complex_I), 2.0 + (3.0 * _Complex_I), 4.0 - (1.0 * _Complex_I)};
        double work[2] = {0.0, 0.0};

        double max_value = zlanhp_(&max_norm, &uplo, &n, ap, work);
        double one_value = zlanhp_(&one_norm, &uplo, &n, ap, work);
        double inf_value = zlanhp_(&inf_norm, &uplo, &n, ap, work);
        double fro_value = zlanhp_(&fro_norm, &uplo, &n, ap, work);

        ASSERT_EQ_DBL(max_value, 4.0, 1.0e-12, "max norm");
        ASSERT_EQ_DBL(one_value, 4.0 + sqrt(13.0), 1.0e-12, "one norm");
        ASSERT_EQ_DBL(inf_value, 4.0 + sqrt(13.0), 1.0e-12, "infinity norm");
        ASSERT_EQ_DBL(fro_value, sqrt(51.0), 1.0e-12, "Frobenius norm");
    }
}

static void test_zlanhp_upper_singleton(void) {
    TEST_SUITE("zlanhp_ upper singleton");
    TEST_CASE("1x1 Hermitian packed matrix uses only the real diagonal part");
    {
        char norm = '1';
        char uplo = 'U';
        int n = 1;
        double _Complex ap[1] = {-6.0 + (8.0 * _Complex_I)};
        double work[1] = {0.0};
        double result = zlanhp_(&norm, &uplo, &n, ap, work);
        ASSERT_EQ_DBL(result, 6.0, 1.0e-12, "diagonal imaginary part ignored");
    }
}

int main(void) {
    test_zlanhp_zero_size();
    test_zlanhp_lower_distinct_norms();
    test_zlanhp_upper_singleton();
    print_test_summary("zlanhp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
