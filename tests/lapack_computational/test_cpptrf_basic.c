/* Test for cpptrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cf(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_cpptrf_basic(void) {
    TEST_SUITE("cpptrf_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        float _Complex ap[1] = {make_cf(1.0F, -2.0F)};
        int info = -123;
        const float _Complex expected_ap[1] = {make_cf(1.0F, -2.0F)};
        cpptrf_(&uplo, &n, ap, &info);
        ASSERT_TRUE(info == 0, "cpptrf_ info for n=0");
        ASSERT_TRUE(compare_complex_float_array_ieee(ap, expected_ap, 1, 0.0F), "cpptrf_ preserves AP");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        float _Complex ap[1] = {make_cf(4.0F, 0.0F)};
        int info = 0;

        cpptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(-1, info, "cpptrf invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        float _Complex ap[1] = {make_cf(4.0F, 0.0F)};
        int info = 0;

        cpptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(-2, info, "cpptrf negative n info");
    }

    TEST_CASE("non positive definite packed matrix reports pivot");
    {
        char uplo = 'U';
        int n = 1;
        float _Complex ap[1] = {make_cf(0.0F, 0.0F)};
        int info = 0;

        cpptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(1, info, "cpptrf non positive definite info");
    }

    TEST_CASE("1x1 upper packed factorization returns square root");
    {
        char uplo = 'U';
        int n = 1;
        float _Complex ap[1] = {make_cf(4.0F, 0.0F)};
        int info = -1;
        float _Complex expected = make_cf(2.0F, 0.0F);

        cpptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(0, info, "cpptrf factorization info");
        ASSERT_TRUE(compare_complex_float_array_ieee(ap, &expected, 1, 1.0E-6F), "cpptrf packed diagonal factor");
    }

    TEST_CASE("2x2 lower packed factorization produces the expected Cholesky factors");
    {
        char uplo = 'L';
        int n = 2;
        float _Complex ap[3] = {
            make_cf(4.0F, 0.0F),
            make_cf(2.0F, 2.0F),
            make_cf(6.0F, 0.0F)
        };
        int info = -1;

        cpptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(0, info, "cpptrf lower 2x2 info");
        ASSERT_TRUE(compare_complex_float_array_ieee(
            ap,
            (const float _Complex[]){
                make_cf(2.0F, 0.0F),
                make_cf(1.0F, 1.0F),
                make_cf(2.0F, 0.0F)
            },
            3,
            1.0E-6F),
            "cpptrf lower 2x2 factors");
    }

    TEST_CASE("2x2 upper packed factorization produces the expected Cholesky factors");
    {
        char uplo = 'U';
        int n = 2;
        float _Complex ap[3] = {
            make_cf(4.0F, 0.0F),
            make_cf(2.0F, -2.0F),
            make_cf(6.0F, 0.0F)
        };
        int info = -1;

        cpptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(0, info, "cpptrf upper 2x2 info");
        ASSERT_TRUE(compare_complex_float_array_ieee(
            ap,
            (const float _Complex[]){
                make_cf(2.0F, 0.0F),
                make_cf(1.0F, -1.0F),
                make_cf(2.0F, 0.0F)
            },
            3,
            1.0E-6F),
            "cpptrf upper 2x2 factors");
    }

    TEST_CASE("reports failure at the second pivot when the Schur complement is nonpositive");
    {
        char uplo = 'L';
        int n = 2;
        float _Complex ap[3] = {
            make_cf(4.0F, 0.0F),
            make_cf(3.0F, 1.0F),
            make_cf(2.0F, 0.0F)
        };
        int info = -1;

        cpptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(2, info, "cpptrf second pivot failure info");
        ASSERT_TRUE(compare_complex_float_array_ieee(
            ap,
            (const float _Complex[]){
                make_cf(2.0F, 0.0F),
                make_cf(1.5F, 0.5F)
            },
            2,
            1.0E-6F),
            "cpptrf second pivot failure preserves leading factors");
    }
}

int main(void) {
    srand(42);
    test_cpptrf_basic();
    print_test_summary("cpptrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
