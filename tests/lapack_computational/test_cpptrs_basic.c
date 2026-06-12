/* Test for cpptrs_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cf(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_cpptrs_basic(void) {
    TEST_SUITE("cpptrs_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int nrhs = 1;
        float _Complex ap[1] = {make_cf(1.0F, -2.0F)};
        float _Complex b[1] = {make_cf(3.0F, 4.0F)};
        int ldb = 1;
        int info = -123;
        const float _Complex expected_ap[1] = {make_cf(1.0F, -2.0F)};
        const float _Complex expected_b[1] = {make_cf(3.0F, 4.0F)};
        cpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);
        ASSERT_TRUE(info == 0, "cpptrs_ info for n=0");
        ASSERT_TRUE(compare_complex_float_array_ieee(ap, expected_ap, 1, 0.0F), "cpptrs_ preserves AP");
        ASSERT_TRUE(compare_complex_float_array_ieee(b, expected_b, 1, 0.0F), "cpptrs_ preserves B");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int nrhs = 1;
        float _Complex ap[1] = {make_cf(2.0F, 0.0F)};
        float _Complex b[1] = {make_cf(8.0F, 4.0F)};
        int ldb = 1;
        int info = 0;

        cpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(-1, info, "cpptrs invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int nrhs = 1;
        float _Complex ap[1] = {make_cf(2.0F, 0.0F)};
        float _Complex b[1] = {make_cf(8.0F, 4.0F)};
        int ldb = 1;
        int info = 0;

        cpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(-2, info, "cpptrs negative n info");
    }

    TEST_CASE("negative nrhs reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int nrhs = -1;
        float _Complex ap[1] = {make_cf(2.0F, 0.0F)};
        float _Complex b[1] = {make_cf(8.0F, 4.0F)};
        int ldb = 1;
        int info = 0;

        cpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(-3, info, "cpptrs negative nrhs info");
    }

    TEST_CASE("short leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        float _Complex ap[3] = {make_cf(2.0F, 0.0F), make_cf(1.0F, 0.5F), make_cf(3.0F, 0.0F)};
        float _Complex b[2] = {make_cf(8.0F, 4.0F), make_cf(21.0F, -3.0F)};
        int ldb = 1;
        int info = 0;

        cpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(-6, info, "cpptrs short ldb info");
    }

    TEST_CASE("1x1 upper-factor solve returns expected solution");
    {
        char uplo = 'U';
        int n = 1;
        int nrhs = 1;
        float _Complex ap[1] = {make_cf(2.0F, 0.0F)};
        float _Complex b[1] = {make_cf(8.0F, 4.0F)};
        int ldb = 1;
        int info = -1;
        float _Complex expected = make_cf(2.0F, 1.0F);

        cpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "cpptrs solve info");
        ASSERT_TRUE(compare_complex_float_array_ieee(b, &expected, 1, 1.0E-6F), "cpptrs solution");
    }

    TEST_CASE("2x2 lower packed solve handles multiple right-hand sides");
    {
        char uplo = 'L';
        int n = 2;
        int nrhs = 2;
        float _Complex ap[3] = {make_cf(2.0F, 0.0F), make_cf(1.0F, 1.0F), make_cf(2.0F, 0.0F)};
        float _Complex b[4] = {
            make_cf(8.0F, -4.0F),
            make_cf(14.0F, 2.0F),
            make_cf(2.0F, -2.0F),
            make_cf(6.0F, 0.0F)
        };
        const float _Complex expected[4] = {
            make_cf(1.0F, 0.0F),
            make_cf(2.0F, 0.0F),
            make_cf(0.0F, 0.0F),
            make_cf(1.0F, 0.0F)
        };
        int ldb = 2;
        int info = -1;

        cpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "cpptrs lower 2x2 info");
        ASSERT_TRUE(compare_complex_float_array_ieee(b, expected, 4, 1.0E-5F), "cpptrs lower rhs solutions");
    }

    TEST_CASE("2x2 upper packed solve handles multiple right-hand sides");
    {
        char uplo = 'U';
        int n = 2;
        int nrhs = 2;
        float _Complex ap[3] = {make_cf(2.0F, 0.0F), make_cf(1.0F, -1.0F), make_cf(2.0F, 0.0F)};
        float _Complex b[4] = {
            make_cf(8.0F, -4.0F),
            make_cf(14.0F, 2.0F),
            make_cf(2.0F, -2.0F),
            make_cf(6.0F, 0.0F)
        };
        const float _Complex expected[4] = {
            make_cf(1.0F, 0.0F),
            make_cf(2.0F, 0.0F),
            make_cf(0.0F, 0.0F),
            make_cf(1.0F, 0.0F)
        };
        int ldb = 2;
        int info = -1;

        cpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(0, info, "cpptrs upper 2x2 info");
        ASSERT_TRUE(compare_complex_float_array_ieee(b, expected, 4, 1.0E-5F), "cpptrs upper rhs solutions");
    }

    TEST_CASE("lower packed solve reports zero second diagonal before solving");
    {
        char uplo = 'L';
        int n = 3;
        int nrhs = 1;
        float _Complex ap[6] = {
            make_cf(2.0F, 0.0F),
            make_cf(1.0F, 0.5F),
            make_cf(-0.5F, 0.25F),
            make_cf(0.0F, 0.0F),
            make_cf(0.25F, -0.75F),
            make_cf(3.0F, 0.0F)
        };
        float _Complex b[3] = {make_cf(7.0F, 1.0F), make_cf(8.0F, -2.0F), make_cf(9.0F, 3.0F)};
        const float _Complex expected_b[3] = {make_cf(7.0F, 1.0F), make_cf(8.0F, -2.0F), make_cf(9.0F, 3.0F)};
        int ldb = 3;
        int info = -1;

        cpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(2, info, "cpptrs lower singular info");
        ASSERT_TRUE(compare_complex_float_array_ieee(b, expected_b, 3, 0.0F), "cpptrs lower singular preserves rhs");
    }

    TEST_CASE("upper packed solve reports zero second diagonal before solving");
    {
        char uplo = 'U';
        int n = 3;
        int nrhs = 1;
        float _Complex ap[6] = {
            make_cf(2.0F, 0.0F),
            make_cf(1.0F, -0.5F),
            make_cf(0.0F, 0.0F),
            make_cf(-0.5F, 0.25F),
            make_cf(0.25F, 0.75F),
            make_cf(3.0F, 0.0F)
        };
        float _Complex b[3] = {make_cf(7.0F, 1.0F), make_cf(8.0F, -2.0F), make_cf(9.0F, 3.0F)};
        const float _Complex expected_b[3] = {make_cf(7.0F, 1.0F), make_cf(8.0F, -2.0F), make_cf(9.0F, 3.0F)};
        int ldb = 3;
        int info = -1;

        cpptrs_(&uplo, &n, &nrhs, ap, b, &ldb, &info);

        ASSERT_EQ_INT(2, info, "cpptrs upper singular info");
        ASSERT_TRUE(compare_complex_float_array_ieee(b, expected_b, 3, 0.0F), "cpptrs upper singular preserves rhs");
    }
}

int main(void) {
    srand(42);
    test_cpptrs_basic();
    print_test_summary("cpptrs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
