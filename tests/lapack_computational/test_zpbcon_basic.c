#include "../test_common.h"
#include <blas_reference.h>

static double _Complex make_zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_zpbcon_basic(void) {
    TEST_SUITE("zpbcon_ basic");
    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int kd = 1;
        int ldab = 1;
        int info = -123;
        int iwork[1] = {17};
        double _Complex ab[1] = {make_zc(2.0, 0.0)};
        double anorm = 7.0;
        double rcond = INFINITY;
        double _Complex work[1] = {make_zc(3.0, 4.0)};
        const int expected_iwork[1] = {17};
        const double _Complex expected_ab[1] = {make_zc(2.0, 0.0)};
        const double _Complex expected_work[1] = {make_zc(3.0, 4.0)};

        zpbcon_(&uplo, &n, &kd, ab, &ldab, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "zpbcon n=0 info");
        ASSERT_TRUE(isinf(rcond), "zpbcon n=0 leaves rcond");
        ASSERT_TRUE(compare_complex_double_array_ieee(ab, expected_ab, 1, 0.0), "zpbcon preserves ab");
        ASSERT_TRUE(compare_complex_double_array_ieee(work, expected_work, 1, 0.0), "zpbcon preserves work");
        ASSERT_TRUE(iwork[0] == expected_iwork[0], "zpbcon preserves iwork");
    }

    TEST_CASE("1x1 conservative estimate");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        int ldab = 1;
        int info = -1;
        int iwork[1] = {0};
        double _Complex ab[1] = {2.0};
        double anorm = 4.0;
        double rcond = -1.0;
        double _Complex work[1] = {0.0};

        zpbcon_(&uplo, &n, &kd, ab, &ldab, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "zpbcon info");
        ASSERT_EQ_DBL(rcond, 0.5, 1.0E-12, "zpbcon rcond");
    }
}

int main(void) {
    srand(42);
    test_zpbcon_basic();
    print_test_summary("zpbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
