/* Test for zpbtrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_zpbtrf_basic(void) {
    TEST_SUITE("zpbtrf_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int kd = 0;
        double _Complex ab[1] = {make_zc(1.0, -2.0)};
        int ldab = 1;
        int info = -123;
        const double _Complex expected_ab[1] = {make_zc(1.0, -2.0)};

        zpbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_TRUE(info == 0, "zpbtrf_ info for n=0");
        ASSERT_TRUE(compare_complex_double_array_ieee(ab, expected_ab, 1, 0.0), "zpbtrf_ preserves AB");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int kd = 0;
        double _Complex ab[1] = {make_zc(4.0, 0.0)};
        int ldab = 1;
        int info = 0;

        zpbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(-1, info, "zpbtrf invalid uplo info");
    }

    TEST_CASE("negative kd reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int kd = -1;
        double _Complex ab[1] = {make_zc(4.0, 0.0)};
        int ldab = 1;
        int info = 0;

        zpbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(-3, info, "zpbtrf negative kd info");
    }

    TEST_CASE("short band leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        double _Complex ab[2] = {make_zc(4.0, 0.0), make_zc(1.0, 0.0)};
        int ldab = 1;
        int info = 0;

        zpbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(-5, info, "zpbtrf short ldab info");
    }

    TEST_CASE("non positive definite diagonal reports failure");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        double _Complex ab[1] = {make_zc(0.0, 0.0)};
        int ldab = 1;
        int info = 0;

        zpbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(1, info, "zpbtrf non positive definite info");
    }

    TEST_CASE("1x1 lower-factor factorization returns expected root");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        double _Complex ab[1] = {make_zc(4.0, 0.0)};
        int ldab = 1;
        int info = -1;
        double _Complex expected[1] = {make_zc(2.0, 0.0)};

        zpbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(0, info, "zpbtrf factor info");
        ASSERT_TRUE(compare_complex_double_array_ieee(ab, expected, 1, 1.0E-12), "zpbtrf factor value");
    }
}

int main(void) {
    srand(42);
    test_zpbtrf_basic();
    print_test_summary("zpbtrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
