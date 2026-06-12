/* Test for zpptri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_zpptri_basic(void) {
    TEST_SUITE("zpptri_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        double _Complex ap[1] = {make_zc(1.0, -2.0)};
        int info = -123;
        const double _Complex expected_ap[1] = {make_zc(1.0, -2.0)};

        zpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 0, "zpptri_ n=0 info");
        ASSERT_TRUE(compare_complex_double_array_ieee(ap, expected_ap, 1, 0.0), "zpptri_ preserves AP");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        double _Complex ap[1] = {make_zc(2.0, 0.0)};
        int info = 0;

        zpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, -1, "zpptri invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'U';
        int n = -1;
        double _Complex ap[1] = {make_zc(2.0, 0.0)};
        int info = 0;

        zpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, -2, "zpptri negative n info");
    }

    TEST_CASE("singular packed factor reports first zero diagonal");
    {
        char uplo = 'U';
        int n = 1;
        double _Complex ap[1] = {make_zc(0.0, 0.0)};
        int info = 0;

        zpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 1, "zpptri singular factor info");
    }

    TEST_CASE("1x1 upper packed inverse returns expected value");
    {
        char uplo = 'U';
        int n = 1;
        double _Complex ap[1] = {make_zc(2.0, 0.0)};
        int info = -1;
        double _Complex expected = make_zc(0.25, 0.0);

        zpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 0, "zpptri inverse info");
        ASSERT_TRUE(compare_complex_double_array_ieee(ap, &expected, 1, 1.0E-12), "zpptri inverse value");
    }

    TEST_CASE("2x2 lower packed inverse matches the dense inverse");
    {
        char uplo = 'L';
        int n = 2;
        double _Complex ap[3] = {
            make_zc(2.0, 0.0),
            make_zc(1.0, 1.0),
            make_zc(2.0, 0.0)
        };
        int info = -1;

        zpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 0, "zpptri lower 2x2 info");
        ASSERT_TRUE(compare_complex_double_array_ieee(
            ap,
            (const double _Complex[]){
                make_zc(0.375, 0.0),
                make_zc(-0.125, -0.125),
                make_zc(0.25, 0.0)
            },
            3,
            1.0E-12),
            "zpptri lower 2x2 inverse");
    }

    TEST_CASE("2x2 upper packed inverse matches the dense inverse");
    {
        char uplo = 'U';
        int n = 2;
        double _Complex ap[3] = {
            make_zc(2.0, 0.0),
            make_zc(1.0, -1.0),
            make_zc(2.0, 0.0)
        };
        int info = -1;

        zpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 0, "zpptri upper 2x2 info");
        ASSERT_TRUE(compare_complex_double_array_ieee(
            ap,
            (const double _Complex[]){
                make_zc(0.375, 0.0),
                make_zc(-0.125, 0.125),
                make_zc(0.25, 0.0)
            },
            3,
            1.0E-12),
            "zpptri upper 2x2 inverse");
    }

    TEST_CASE("reports the second diagonal when the packed factor is singular later");
    {
        char uplo = 'L';
        int n = 2;
        double _Complex ap[3] = {
            make_zc(2.0, 0.0),
            make_zc(1.0, 1.0),
            make_zc(0.0, 0.0)
        };
        int info = -1;
        double _Complex expected_first = make_zc(0.5, 0.0);

        zpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 2, "zpptri second diagonal singular info");
        ASSERT_TRUE(compare_complex_double_array_ieee(ap, &expected_first, 1, 1.0E-12), "zpptri second diagonal singular first inverse diag");
    }
}

int main(void) {
    srand(42);
    test_zpptri_basic();
    print_test_summary("zpptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
