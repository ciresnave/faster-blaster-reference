#include "../test_common.h"
#include <blas_reference.h>

static void test_zpbequ_basic(void) {
    TEST_SUITE("zpbequ_ basic");
    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int kd = 1;
        int ldab = 1;
        int info = -123;
        double _Complex ab[1] = {9.0};
        double s[1] = {INFINITY};
        double scond = INFINITY;
        double amax = -0.0;
        const double _Complex expected_ab[1] = {9.0};
        const double expected_s[1] = {INFINITY};

        zpbequ_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "zpbequ n=0 info");
        ASSERT_TRUE(compare_complex_double_array_ieee(ab, expected_ab, 1, 0.0), "zpbequ preserves ab");
        ASSERT_TRUE(compare_double_array_ieee(s, expected_s, 1, 0.0), "zpbequ preserves s");
        ASSERT_TRUE(isinf(scond), "zpbequ leaves scond");
        ASSERT_EQ_DBL(amax, -0.0, 0.0, "zpbequ leaves amax");
    }

    TEST_CASE("1x1 diagonal equilibration");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        int ldab = 1;
        int info = -1;
        double _Complex ab[1] = {9.0};
        double s[1] = {0.0};
        double scond = -1.0;
        double amax = -1.0;

        zpbequ_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "zpbequ info");
        ASSERT_EQ_DBL(s[0], 1.0 / 3.0, 1.0E-12, "zpbequ scale");
        ASSERT_EQ_DBL(scond, 1.0, 1.0E-12, "zpbequ scond");
        ASSERT_EQ_DBL(amax, 9.0, 1.0E-12, "zpbequ amax");
    }
}

int main(void) {
    srand(42);
    test_zpbequ_basic();
    print_test_summary("zpbequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
