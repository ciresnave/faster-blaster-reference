/* Tests for zlanhb_ - norm of complex Hermitian band matrix */
#include "../test_common.h"
#include <math.h>

extern double zlanhb_(char *norm, char *uplo, int *n, int *k, double _Complex *ab, int *ldab, double *work);

static void test_zlanhb_zero_size(void) {
    TEST_SUITE("zlanhb_ quick return");
    TEST_CASE("n <= 0 returns zero");
    {
        char norm = 'M';
        char uplo = 'L';
        int n = 0;
        int k = 0;
        int ldab = 1;
        double _Complex ab[1] = {0.0 + (0.0 * _Complex_I)};
        double work[1] = {0.0};
        double result = zlanhb_(&norm, &uplo, &n, &k, ab, &ldab, work);
        ASSERT_EQ_DBL(result, 0.0, 1.0e-12, "quick return");
    }
}

static void test_zlanhb_lower_distinct_norms(void) {
    TEST_SUITE("zlanhb_ lower band norms");
    TEST_CASE("stored lower band defines a Hermitian matrix and ignores diagonal imaginary parts");
    {
        char max_norm = 'm';
        char one_norm = 'O';
        char inf_norm = 'i';
        char fro_norm = 'E';
        char uplo = 'L';
        int n = 2;
        int k = 1;
        int ldab = 2;
        double _Complex ab[4] = {3.0 + (4.0 * _Complex_I), 2.0 + (3.0 * _Complex_I), 4.0 - (1.0 * _Complex_I),
                                 91.0 + (17.0 * _Complex_I)};
        double work[2] = {0.0, 0.0};

        double max_value = zlanhb_(&max_norm, &uplo, &n, &k, ab, &ldab, work);
        double one_value = zlanhb_(&one_norm, &uplo, &n, &k, ab, &ldab, work);
        double inf_value = zlanhb_(&inf_norm, &uplo, &n, &k, ab, &ldab, work);
        double fro_value = zlanhb_(&fro_norm, &uplo, &n, &k, ab, &ldab, work);

        ASSERT_EQ_DBL(max_value, 4.0, 1.0e-12, "max norm");
        ASSERT_EQ_DBL(one_value, 4.0 + sqrt(13.0), 1.0e-12, "one norm");
        ASSERT_EQ_DBL(inf_value, 4.0 + sqrt(13.0), 1.0e-12, "infinity norm");
        ASSERT_EQ_DBL(fro_value, sqrt(51.0), 1.0e-12, "Frobenius norm");
    }
}

static void test_zlanhb_upper_singleton(void) {
    TEST_SUITE("zlanhb_ upper singleton");
    TEST_CASE("1x1 Hermitian band matrix uses only the real diagonal part");
    {
        char norm = '1';
        char uplo = 'U';
        int n = 1;
        int k = 0;
        int ldab = 1;
        double _Complex ab[1] = {-6.0 + (8.0 * _Complex_I)};
        double work[1] = {0.0};
        double result = zlanhb_(&norm, &uplo, &n, &k, ab, &ldab, work);
        ASSERT_EQ_DBL(result, 6.0, 1.0e-12, "diagonal imaginary part ignored");
    }
}

int main(void) {
    test_zlanhb_zero_size();
    test_zlanhb_lower_distinct_norms();
    test_zlanhb_upper_singleton();
    print_test_summary("zlanhb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
