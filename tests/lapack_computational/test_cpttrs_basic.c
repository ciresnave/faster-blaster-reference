/* Test for cpttrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cf(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_cpttrs_basic(void) {
    TEST_SUITE("cpttrs_ basic");
    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        float d[1] = {NAN};
        float _Complex e[1] = {make_cf(1.0F, -2.0F)};
        float _Complex b[1] = {make_cf(3.0F, 4.0F)};
        int ldb = 1;
        int info = -123;
        const float expected_d[1] = {NAN};
        const float _Complex expected_e[1] = {make_cf(1.0F, -2.0F)};
        const float _Complex expected_b[1] = {make_cf(3.0F, 4.0F)};

        cpttrs_(&uplo, &n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "cpttrs n=0 info");
        ASSERT_TRUE(compare_float_array_ieee(d, expected_d, 1, 0.0F), "cpttrs preserves d");
        ASSERT_TRUE(compare_complex_float_array_ieee(e, expected_e, 1, 0.0F), "cpttrs preserves e");
        ASSERT_TRUE(compare_complex_float_array_ieee(b, expected_b, 1, 0.0F), "cpttrs preserves B");
    }

    TEST_CASE("1x1 solve scales rhs by diagonal");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = 1;
        float d[1] = {4.0F};
        float _Complex e[1] = {make_cf(1.0F, -2.0F)};
        float _Complex b[1] = {make_cf(8.0F, 4.0F)};
        int ldb = 1;
        int info = -123;
        const float _Complex expected_e[1] = {make_cf(1.0F, -2.0F)};
        const float _Complex expected_b[1] = {make_cf(2.0F, 1.0F)};

        cpttrs_(&uplo, &n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "cpttrs 1x1 info");
        ASSERT_TRUE(compare_complex_float_array_ieee(b, expected_b, 1, 1.0E-7F), "cpttrs 1x1 solution");
        ASSERT_TRUE(compare_complex_float_array_ieee(e, expected_e, 1, 0.0F), "cpttrs 1x1 offdiagonal untouched");
    }

    TEST_CASE("2x2 lower-stored factorization solves a coupled Hermitian system");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        float d[2] = {4.0F, 5.0F};
        float _Complex e[1] = {make_cf(1.0F, 1.0F)};
        float _Complex b[2] = {make_cf(5.0F, 1.0F), make_cf(10.0F, -3.0F)};
        int ldb = 2;
        int info = -123;

        cpttrf_(&n, d, e, &info);
        ASSERT_EQ_INT(0, info, "cpttrs lower factorization info");

        info = -123;
        cpttrs_(&uplo, &n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "cpttrs lower solve info");
        ASSERT_EQ_FLT(__real__(b[0]), 1.0F, 1.0E-6F, "cpttrs lower x[0].real");
        ASSERT_EQ_FLT(__imag__(b[0]), 1.0F, 1.0E-6F, "cpttrs lower x[0].imag");
        ASSERT_EQ_FLT(__real__(b[1]), 2.0F, 1.0E-6F, "cpttrs lower x[1].real");
        ASSERT_EQ_FLT(__imag__(b[1]), -1.0F, 1.0E-6F, "cpttrs lower x[1].imag");
    }

    TEST_CASE("2x2 upper-stored factorization solves the same Hermitian system");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 1;
        float d[2] = {4.0F, 5.0F};
        float _Complex e[1] = {make_cf(1.0F, -1.0F)};
        float _Complex b[2] = {make_cf(5.0F, 1.0F), make_cf(10.0F, -3.0F)};
        int ldb = 2;
        int info = -123;

        cpttrf_(&n, d, e, &info);
        ASSERT_EQ_INT(0, info, "cpttrs upper factorization info");

        info = -123;
        cpttrs_(&uplo, &n, &nrhs, d, e, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "cpttrs upper solve info");
        ASSERT_EQ_FLT(__real__(b[0]), 1.0F, 1.0E-6F, "cpttrs upper x[0].real");
        ASSERT_EQ_FLT(__imag__(b[0]), 1.0F, 1.0E-6F, "cpttrs upper x[0].imag");
        ASSERT_EQ_FLT(__real__(b[1]), 2.0F, 1.0E-6F, "cpttrs upper x[1].real");
        ASSERT_EQ_FLT(__imag__(b[1]), -1.0F, 1.0E-6F, "cpttrs upper x[1].imag");
    }
}

int main(void) {
    srand(42);
    test_cpttrs_basic();
    print_test_summary("cpttrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
