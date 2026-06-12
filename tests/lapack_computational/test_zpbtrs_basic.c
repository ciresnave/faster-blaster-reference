/* Test for zpbtrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_zpbtrs_basic(void) {
    TEST_SUITE("zpbtrs_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int kd = 0;
        int nrhs = 1;
        double _Complex ab[1] = {make_zc(1.0, -2.0)};
        int ldab = 1;
        double _Complex b[1] = {make_zc(3.0, 4.0)};
        int ldb = 1;
        int info = -123;
        const double _Complex expected_ab[1] = {make_zc(1.0, -2.0)};
        const double _Complex expected_b[1] = {make_zc(3.0, 4.0)};
        zpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
        ASSERT_TRUE(info == 0, "zpbtrs_ info for n=0");
        ASSERT_TRUE(compare_complex_double_array_ieee(ab, expected_ab, 1, 0.0), "zpbtrs_ preserves AB");
        ASSERT_TRUE(compare_complex_double_array_ieee(b, expected_b, 1, 0.0), "zpbtrs_ preserves B");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int kd = 0;
        int nrhs = 1;
        double _Complex ab[1] = {make_zc(2.0, 0.0)};
        int ldab = 1;
        double _Complex b[1] = {make_zc(8.0, 4.0)};
        int ldb = 1;
        int info = 0;

        zpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(-1, info, "zpbtrs invalid uplo info");
    }

    TEST_CASE("negative kd reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int kd = -1;
        int nrhs = 1;
        double _Complex ab[1] = {make_zc(2.0, 0.0)};
        int ldab = 1;
        double _Complex b[1] = {make_zc(8.0, 4.0)};
        int ldb = 1;
        int info = 0;

        zpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(-3, info, "zpbtrs negative kd info");
    }

    TEST_CASE("short band leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        double _Complex ab[2] = {make_zc(2.0, 0.0), make_zc(0.5, -0.25)};
        int ldab = 1;
        double _Complex b[2] = {make_zc(8.0, 4.0), make_zc(3.0, -1.0)};
        int ldb = 2;
        int info = 0;

        zpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(-6, info, "zpbtrs short ldab info");
    }

    TEST_CASE("short right-hand-side leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        double _Complex ab[4] = {make_zc(2.0, 0.0), make_zc(0.5, -0.25), make_zc(3.0, 0.0), make_zc(0.0, 0.0)};
        int ldab = 2;
        double _Complex b[2] = {make_zc(8.0, 4.0), make_zc(3.0, -1.0)};
        int ldb = 1;
        int info = 0;

        zpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(-8, info, "zpbtrs short ldb info");
    }

    TEST_CASE("1x1 lower-factor solve returns expected solution");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        int nrhs = 1;
        double _Complex ab[1] = {make_zc(2.0, 0.0)};
        int ldab = 1;
        double _Complex b[1] = {make_zc(8.0, 4.0)};
        int ldb = 1;
        int info = -1;
        double _Complex expected[1] = {make_zc(2.0, 1.0)};

        zpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "zpbtrs solve info");
        ASSERT_TRUE(compare_complex_double_array_ieee(b, expected, 1, 1.0E-12), "zpbtrs solution");
    }
}

int main(void) {
    srand(42);
    test_zpbtrs_basic();
    print_test_summary("zpbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
