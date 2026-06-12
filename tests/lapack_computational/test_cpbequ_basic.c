#include "../test_common.h"
#include <blas_reference.h>

static void test_cpbequ_basic(void) {
    TEST_SUITE("cpbequ_ basic");
    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int kd = 1;
        int ldab = 1;
        int info = -123;
        float _Complex ab[1] = {4.0F};
        float s[1] = {INFINITY};
        float scond = INFINITY;
        float amax = -0.0F;
        const float _Complex expected_ab[1] = {4.0F};
        const float expected_s[1] = {INFINITY};

        cpbequ_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "cpbequ n=0 info");
        ASSERT_TRUE(compare_complex_float_array_ieee(ab, expected_ab, 1, 0.0F), "cpbequ preserves ab");
        ASSERT_TRUE(compare_float_array_ieee(s, expected_s, 1, 0.0F), "cpbequ preserves s");
        ASSERT_TRUE(isinf(scond), "cpbequ leaves scond");
        ASSERT_EQ_FLT(amax, -0.0F, 0.0F, "cpbequ leaves amax");
    }

    TEST_CASE("1x1 diagonal equilibration");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        int ldab = 1;
        int info = -1;
        float _Complex ab[1] = {4.0F};
        float s[1] = {0.0F};
        float scond = -1.0F;
        float amax = -1.0F;

        cpbequ_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "cpbequ info");
        ASSERT_EQ_FLT(s[0], 0.5F, 1.0E-7F, "cpbequ scale");
        ASSERT_EQ_FLT(scond, 1.0F, 1.0E-7F, "cpbequ scond");
        ASSERT_EQ_FLT(amax, 4.0F, 1.0E-7F, "cpbequ amax");
    }
}

int main(void) {
    srand(42);
    test_cpbequ_basic();
    print_test_summary("cpbequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
