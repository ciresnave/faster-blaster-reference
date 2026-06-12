/* Test for zpptrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_zpptrf_basic(void) {
    TEST_SUITE("zpptrf_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        double _Complex ap[1] = {make_zc(1.0, -2.0)};
        int info = -123;
        const double _Complex expected_ap[1] = {make_zc(1.0, -2.0)};
        zpptrf_(&uplo, &n, ap, &info);
        ASSERT_TRUE(info == 0, "zpptrf_ info for n=0");
        ASSERT_TRUE(compare_complex_double_array_ieee(ap, expected_ap, 1, 0.0), "zpptrf_ preserves AP");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        double _Complex ap[1] = {make_zc(4.0, 0.0)};
        int info = 0;

        zpptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(-1, info, "zpptrf invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        double _Complex ap[1] = {make_zc(4.0, 0.0)};
        int info = 0;

        zpptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(-2, info, "zpptrf negative n info");
    }

    TEST_CASE("non positive definite packed matrix reports pivot");
    {
        char uplo = 'U';
        int n = 1;
        double _Complex ap[1] = {make_zc(0.0, 0.0)};
        int info = 0;

        zpptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(1, info, "zpptrf non positive definite info");
    }

    TEST_CASE("1x1 upper packed factorization returns square root");
    {
        char uplo = 'U';
        int n = 1;
        double _Complex ap[1] = {make_zc(4.0, 0.0)};
        int info = -1;
        double _Complex expected = make_zc(2.0, 0.0);

        zpptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(0, info, "zpptrf factorization info");
        ASSERT_TRUE(compare_complex_double_array_ieee(ap, &expected, 1, 1.0E-12), "zpptrf packed diagonal factor");
    }

    TEST_CASE("2x2 lower packed factorization produces the expected Cholesky factors");
    {
        char uplo = 'L';
        int n = 2;
        double _Complex ap[3] = {
            make_zc(4.0, 0.0),
            make_zc(2.0, 2.0),
            make_zc(6.0, 0.0)
        };
        int info = -1;

        zpptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(0, info, "zpptrf lower 2x2 info");
        ASSERT_TRUE(compare_complex_double_array_ieee(
            ap,
            (const double _Complex[]){
                make_zc(2.0, 0.0),
                make_zc(1.0, 1.0),
                make_zc(2.0, 0.0)
            },
            3,
            1.0E-12),
            "zpptrf lower 2x2 factors");
    }

    TEST_CASE("2x2 upper packed factorization produces the expected Cholesky factors");
    {
        char uplo = 'U';
        int n = 2;
        double _Complex ap[3] = {
            make_zc(4.0, 0.0),
            make_zc(2.0, -2.0),
            make_zc(6.0, 0.0)
        };
        int info = -1;

        zpptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(0, info, "zpptrf upper 2x2 info");
        ASSERT_TRUE(compare_complex_double_array_ieee(
            ap,
            (const double _Complex[]){
                make_zc(2.0, 0.0),
                make_zc(1.0, -1.0),
                make_zc(2.0, 0.0)
            },
            3,
            1.0E-12),
            "zpptrf upper 2x2 factors");
    }

    TEST_CASE("reports failure at the second pivot when the Schur complement is nonpositive");
    {
        char uplo = 'L';
        int n = 2;
        double _Complex ap[3] = {
            make_zc(4.0, 0.0),
            make_zc(3.0, 1.0),
            make_zc(2.0, 0.0)
        };
        int info = -1;

        zpptrf_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(2, info, "zpptrf second pivot failure info");
        ASSERT_TRUE(compare_complex_double_array_ieee(
            ap,
            (const double _Complex[]){
                make_zc(2.0, 0.0),
                make_zc(1.5, 0.5)
            },
            2,
            1.0E-12),
            "zpptrf second pivot failure preserves leading factors");
    }
}

int main(void) {
    srand(42);
    test_zpptrf_basic();
    print_test_summary("zpptrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
