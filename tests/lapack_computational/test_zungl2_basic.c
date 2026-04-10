/* Deterministic tests for zungl2_. */
#include "../test_common.h"

extern void zungl2_(int * m, int * n, int * k, double _Complex * a, int * lda, const double _Complex * tau, double _Complex * work, int * info);

static void test_zungl2_basic(void) {
    TEST_SUITE("zungl2_ basic");

    TEST_CASE("Rejects n smaller than m");
    {
        int m = 2;
        int n = 1;
        int k = 1;
        double _Complex a[2] = {(0.0 + (0.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I))};
        int lda = 2;
        double _Complex tau[1] = {(0.0 + (0.0 * _Complex_I))};
        double _Complex work[2] = {(0.0 + (0.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I))};
        int info = -1;

        zungl2_(&m, &n, &k, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, -2, "zungl2_ rejects n < m");
    }

    TEST_CASE("k zero yields identity");
    {
        int m = 2;
        int n = 2;
        int k = 0;
        double _Complex a[4] = {(5.0 + (0.0 * _Complex_I)), (6.0 + (0.0 * _Complex_I)), (7.0 + (0.0 * _Complex_I)),
                                (8.0 + (0.0 * _Complex_I))};
        int lda = 2;
        double _Complex tau[1] = {(0.0 + (0.0 * _Complex_I))};
        double _Complex work[2] = {(0.0 + (0.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I))};
        int info = -1;

        zungl2_(&m, &n, &k, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "zungl2_ accepts k=0");
        ASSERT_EQ_DBL(creal(a[0]), 1.0, 1.0e-12, "zungl2_ writes identity (0,0)");
        ASSERT_EQ_DBL(creal(a[1]), 0.0, 1.0e-12, "zungl2_ writes identity (1,0)");
        ASSERT_EQ_DBL(creal(a[2]), 0.0, 1.0e-12, "zungl2_ writes identity (0,1)");
        ASSERT_EQ_DBL(creal(a[3]), 1.0, 1.0e-12, "zungl2_ writes identity (1,1)");
    }

    TEST_CASE("Single reflector flips first row sign");
    {
        int m = 1;
        int n = 2;
        int k = 1;
        double _Complex a[2] = {(7.0 + (0.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I))};
        int lda = 1;
        double _Complex tau[1] = {(2.0 + (0.0 * _Complex_I))};
        double _Complex work[2] = {(0.0 + (0.0 * _Complex_I)), (0.0 + (0.0 * _Complex_I))};
        int info = -1;

        zungl2_(&m, &n, &k, a, &lda, tau, work, &info);
        ASSERT_EQ_INT(info, 0, "zungl2_ builds a unitary row");
        ASSERT_EQ_DBL(creal(a[0]), -1.0, 1.0e-12, "zungl2_ flips the first row entry");
        ASSERT_EQ_DBL(cimag(a[0]), 0.0, 1.0e-12, "zungl2_ keeps the first row entry real");
        ASSERT_EQ_DBL(creal(a[1]), 0.0, 1.0e-12, "zungl2_ keeps the tail zero");
        ASSERT_EQ_DBL(cimag(a[1]), 0.0, 1.0e-12, "zungl2_ keeps the tail imaginary part zero");
    }
}

int main(void) {
    srand(42);
    test_zungl2_basic();
    print_test_summary("zungl2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
