/* Test for cpbtrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cf(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_cpbtrf_basic(void) {
    TEST_SUITE("cpbtrf_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int kd = 0;
        float _Complex ab[1] = {make_cf(1.0F, -2.0F)};
        int ldab = 1;
        int info = -123;
        const float _Complex expected_ab[1] = {make_cf(1.0F, -2.0F)};

        cpbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_TRUE(info == 0, "cpbtrf_ info for n=0");
        ASSERT_TRUE(compare_complex_float_array_ieee(ab, expected_ab, 1, 0.0F), "cpbtrf_ preserves AB");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int kd = 0;
        float _Complex ab[1] = {make_cf(4.0F, 0.0F)};
        int ldab = 1;
        int info = 0;

        cpbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(-1, info, "cpbtrf invalid uplo info");
    }

    TEST_CASE("negative kd reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int kd = -1;
        float _Complex ab[1] = {make_cf(4.0F, 0.0F)};
        int ldab = 1;
        int info = 0;

        cpbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(-3, info, "cpbtrf negative kd info");
    }

    TEST_CASE("short band leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        float _Complex ab[2] = {make_cf(4.0F, 0.0F), make_cf(1.0F, 0.0F)};
        int ldab = 1;
        int info = 0;

        cpbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(-5, info, "cpbtrf short ldab info");
    }

    TEST_CASE("non positive definite diagonal reports failure");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        float _Complex ab[1] = {make_cf(0.0F, 0.0F)};
        int ldab = 1;
        int info = 0;

        cpbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(1, info, "cpbtrf non positive definite info");
    }

    TEST_CASE("1x1 lower-factor factorization returns expected root");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        float _Complex ab[1] = {make_cf(4.0F, 0.0F)};
        int ldab = 1;
        int info = -1;
        float _Complex expected[1] = {make_cf(2.0F, 0.0F)};

        cpbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(0, info, "cpbtrf factor info");
        ASSERT_TRUE(compare_complex_float_array_ieee(ab, expected, 1, 1.0E-6F), "cpbtrf factor value");
    }
}

int main(void) {
    srand(42);
    test_cpbtrf_basic();
    print_test_summary("cpbtrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
