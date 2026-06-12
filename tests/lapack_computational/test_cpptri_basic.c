/* Test for cpptri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cf(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_cpptri_basic(void) {
    TEST_SUITE("cpptri_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        float _Complex ap[1] = {make_cf(1.0F, -2.0F)};
        int info = -123;
        const float _Complex expected_ap[1] = {make_cf(1.0F, -2.0F)};

        cpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 0, "cpptri_ n=0 info");
        ASSERT_TRUE(compare_complex_float_array_ieee(ap, expected_ap, 1, 0.0F), "cpptri_ preserves AP");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        float _Complex ap[1] = {make_cf(2.0F, 0.0F)};
        int info = 0;

        cpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, -1, "cpptri invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'U';
        int n = -1;
        float _Complex ap[1] = {make_cf(2.0F, 0.0F)};
        int info = 0;

        cpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, -2, "cpptri negative n info");
    }

    TEST_CASE("singular packed factor reports first zero diagonal");
    {
        char uplo = 'U';
        int n = 1;
        float _Complex ap[1] = {make_cf(0.0F, 0.0F)};
        int info = 0;

        cpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 1, "cpptri singular factor info");
    }

    TEST_CASE("1x1 upper packed inverse returns expected value");
    {
        char uplo = 'U';
        int n = 1;
        float _Complex ap[1] = {make_cf(2.0F, 0.0F)};
        int info = -1;
        float _Complex expected = make_cf(0.25F, 0.0F);

        cpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 0, "cpptri inverse info");
        ASSERT_TRUE(compare_complex_float_array_ieee(ap, &expected, 1, 1.0E-6F), "cpptri inverse value");
    }

    TEST_CASE("2x2 lower packed inverse matches the dense inverse");
    {
        char uplo = 'L';
        int n = 2;
        float _Complex ap[3] = {
            make_cf(2.0F, 0.0F),
            make_cf(1.0F, 1.0F),
            make_cf(2.0F, 0.0F)
        };
        int info = -1;

        cpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 0, "cpptri lower 2x2 info");
        ASSERT_TRUE(compare_complex_float_array_ieee(
            ap,
            (const float _Complex[]){
                make_cf(0.375F, 0.0F),
                make_cf(-0.125F, -0.125F),
                make_cf(0.25F, 0.0F)
            },
            3,
            1.0E-6F),
            "cpptri lower 2x2 inverse");
    }

    TEST_CASE("2x2 upper packed inverse matches the dense inverse");
    {
        char uplo = 'U';
        int n = 2;
        float _Complex ap[3] = {
            make_cf(2.0F, 0.0F),
            make_cf(1.0F, -1.0F),
            make_cf(2.0F, 0.0F)
        };
        int info = -1;

        cpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 0, "cpptri upper 2x2 info");
        ASSERT_TRUE(compare_complex_float_array_ieee(
            ap,
            (const float _Complex[]){
                make_cf(0.375F, 0.0F),
                make_cf(-0.125F, 0.125F),
                make_cf(0.25F, 0.0F)
            },
            3,
            1.0E-6F),
            "cpptri upper 2x2 inverse");
    }

    TEST_CASE("reports the second diagonal when the packed factor is singular later");
    {
        char uplo = 'L';
        int n = 2;
        float _Complex ap[3] = {
            make_cf(2.0F, 0.0F),
            make_cf(1.0F, 1.0F),
            make_cf(0.0F, 0.0F)
        };
        int info = -1;
        float _Complex expected_first = make_cf(0.5F, 0.0F);

        cpptri_(&uplo, &n, ap, &info);

        ASSERT_EQ_INT(info, 2, "cpptri second diagonal singular info");
        ASSERT_TRUE(compare_complex_float_array_ieee(ap, &expected_first, 1, 1.0E-6F), "cpptri second diagonal singular first inverse diag");
    }
}

int main(void) {
    srand(42);
    test_cpptri_basic();
    print_test_summary("cpptri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
