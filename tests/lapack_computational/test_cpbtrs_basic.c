/* Test for cpbtrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cf(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_cpbtrs_basic(void) {
    TEST_SUITE("cpbtrs_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int kd = 0;
        int nrhs = 1;
        float _Complex ab[1] = {make_cf(1.0F, -2.0F)};
        int ldab = 1;
        float _Complex b[1] = {make_cf(3.0F, 4.0F)};
        int ldb = 1;
        int info = -123;
        const float _Complex expected_ab[1] = {make_cf(1.0F, -2.0F)};
        const float _Complex expected_b[1] = {make_cf(3.0F, 4.0F)};
        cpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);
        ASSERT_TRUE(info == 0, "cpbtrs_ info for n=0");
        ASSERT_TRUE(compare_complex_float_array_ieee(ab, expected_ab, 1, 0.0F), "cpbtrs_ preserves AB");
        ASSERT_TRUE(compare_complex_float_array_ieee(b, expected_b, 1, 0.0F), "cpbtrs_ preserves B");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int kd = 0;
        int nrhs = 1;
        float _Complex ab[1] = {make_cf(2.0F, 0.0F)};
        int ldab = 1;
        float _Complex b[1] = {make_cf(8.0F, 4.0F)};
        int ldb = 1;
        int info = 0;

        cpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(-1, info, "cpbtrs invalid uplo info");
    }

    TEST_CASE("negative kd reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int kd = -1;
        int nrhs = 1;
        float _Complex ab[1] = {make_cf(2.0F, 0.0F)};
        int ldab = 1;
        float _Complex b[1] = {make_cf(8.0F, 4.0F)};
        int ldb = 1;
        int info = 0;

        cpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(-3, info, "cpbtrs negative kd info");
    }

    TEST_CASE("short band leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        float _Complex ab[2] = {make_cf(2.0F, 0.0F), make_cf(0.5F, -0.25F)};
        int ldab = 1;
        float _Complex b[2] = {make_cf(8.0F, 4.0F), make_cf(3.0F, -1.0F)};
        int ldb = 2;
        int info = 0;

        cpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(-6, info, "cpbtrs short ldab info");
    }

    TEST_CASE("short right-hand-side leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        float _Complex ab[4] = {make_cf(2.0F, 0.0F), make_cf(0.5F, -0.25F), make_cf(3.0F, 0.0F), make_cf(0.0F, 0.0F)};
        int ldab = 2;
        float _Complex b[2] = {make_cf(8.0F, 4.0F), make_cf(3.0F, -1.0F)};
        int ldb = 1;
        int info = 0;

        cpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(-8, info, "cpbtrs short ldb info");
    }

    TEST_CASE("1x1 lower-factor solve returns expected solution");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        int nrhs = 1;
        float _Complex ab[1] = {make_cf(2.0F, 0.0F)};
        int ldab = 1;
        float _Complex b[1] = {make_cf(8.0F, 4.0F)};
        int ldb = 1;
        int info = -1;
        float _Complex expected[1] = {make_cf(2.0F, 1.0F)};

        cpbtrs_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "cpbtrs solve info");
        ASSERT_TRUE(compare_complex_float_array_ieee(b, expected, 1, 1.0E-6F), "cpbtrs solution");
    }
}

int main(void) {
    srand(42);
    test_cpbtrs_basic();
    print_test_summary("cpbtrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
