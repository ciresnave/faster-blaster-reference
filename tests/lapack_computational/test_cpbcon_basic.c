#include "../test_common.h"
#include <blas_reference.h>

static float _Complex make_cf(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_cpbcon_basic(void) {
    TEST_SUITE("cpbcon_ basic");
    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int kd = 1;
        int ldab = 1;
        int info = -123;
        int iwork[1] = {17};
        float _Complex ab[1] = {make_cf(2.0F, 0.0F)};
        float anorm = 7.0F;
        float rcond = INFINITY;
        float _Complex work[1] = {make_cf(3.0F, 4.0F)};
        const int expected_iwork[1] = {17};
        const float _Complex expected_ab[1] = {make_cf(2.0F, 0.0F)};
        const float _Complex expected_work[1] = {make_cf(3.0F, 4.0F)};

        cpbcon_(&uplo, &n, &kd, ab, &ldab, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "cpbcon n=0 info");
        ASSERT_TRUE(isinf(rcond), "cpbcon n=0 leaves rcond");
        ASSERT_TRUE(compare_complex_float_array_ieee(ab, expected_ab, 1, 0.0F), "cpbcon preserves ab");
        ASSERT_TRUE(compare_complex_float_array_ieee(work, expected_work, 1, 0.0F), "cpbcon preserves work");
        ASSERT_TRUE(iwork[0] == expected_iwork[0], "cpbcon preserves iwork");
    }

    TEST_CASE("1x1 conservative estimate");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        int ldab = 1;
        int info = -1;
        int iwork[1] = {0};
        float _Complex ab[1] = {2.0F};
        float anorm = 4.0F;
        float rcond = -1.0F;
        float _Complex work[1] = {0.0F};

        cpbcon_(&uplo, &n, &kd, ab, &ldab, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "cpbcon info");
        ASSERT_EQ_FLT(rcond, 0.5F, 1.0E-7F, "cpbcon rcond");
    }
}

int main(void) {
    srand(42);
    test_cpbcon_basic();
    print_test_summary("cpbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
