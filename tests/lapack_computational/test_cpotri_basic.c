/* Test for cpotri_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cf(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_cpotri_basic(void) {
    TEST_SUITE("cpotri_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        float _Complex a[1] = {make_cf(1.0F, -2.0F)};
        int lda = 1;
        int info = -123;
        const float _Complex expected_a[1] = {make_cf(1.0F, -2.0F)};
        cpotri_(&uplo, &n, a, &lda, &info);
        ASSERT_TRUE(info == 0, "cpotri_ info for n=0");
        ASSERT_TRUE(compare_complex_float_array_ieee(a, expected_a, 1, 0.0F), "cpotri_ preserves A");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        float _Complex a[1] = {make_cf(2.0F, 0.0F)};
        int lda = 1;
        int info = 0;

        cpotri_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(-1, info, "cpotri invalid uplo info");
    }

    TEST_CASE("negative order reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        float _Complex a[1] = {make_cf(2.0F, 0.0F)};
        int lda = 1;
        int info = 0;

        cpotri_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(-2, info, "cpotri negative n info");
    }

    TEST_CASE("short leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        float _Complex a[4] = {make_cf(2.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(1.0F, 0.5F), make_cf(3.0F, 0.0F)};
        int lda = 1;
        int info = 0;

        cpotri_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(-4, info, "cpotri short lda info");
    }

    TEST_CASE("singular factor reports first zero diagonal");
    {
        char uplo = 'U';
        int n = 1;
        float _Complex a[1] = {make_cf(0.0F, 0.0F)};
        int lda = 1;
        int info = 0;

        cpotri_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(1, info, "cpotri singular factor info");
        ASSERT_TRUE(compare_complex_float_array_ieee(a, (const float _Complex[]){make_cf(0.0F, 0.0F)}, 1, 0.0F),
                    "cpotri singular factor preserved entry");
    }

    TEST_CASE("1x1 upper-factor inverse returns expected result");
    {
        char uplo = 'U';
        int n = 1;
        float _Complex a[1] = {make_cf(2.0F, 0.0F)};
        int lda = 1;
        int info = -1;
        float _Complex expected[1] = {make_cf(0.25F, 0.0F)};

        cpotri_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(0, info, "cpotri inverse info");
        ASSERT_TRUE(compare_complex_float_array_ieee(a, expected, 1, 1.0E-6F), "cpotri inverse value");
    }
}

int main(void) {
    srand(42);
    test_cpotri_basic();
    print_test_summary("cpotri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
