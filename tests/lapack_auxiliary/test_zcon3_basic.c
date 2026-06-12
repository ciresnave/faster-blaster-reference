/* Tests for zcon3_ */
#include "../test_common.h"

extern void zcon3_(int *n, double _Complex *a, int *lda, double *anorm, double *rcond, int *info);

static double _Complex fb_test_zcon3_make(double real_part, double imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static void test_zcon3_basic(void) {
    TEST_SUITE("zcon3_ basic");

    TEST_CASE("Quick return for n=0");
    {
        int n = 0;
        int lda = 1;
        double anorm = 0.0;
        double rcond = -1.0;
        int info = -1;

        zcon3_(&n, NULL, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "zcon3_ quick return info");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0e-12, "zcon3_ quick return rcond");
    }

    TEST_CASE("Zero supplied norm returns zero reciprocal condition");
    {
        int n = 2;
        int lda = 2;
        double _Complex a[4] = {fb_test_zcon3_make(1.0, 0.0), fb_test_zcon3_make(0.0, 0.0),
                                fb_test_zcon3_make(0.0, 0.0), fb_test_zcon3_make(2.0, 0.0)};
        double anorm = 0.0;
        double rcond = -1.0;
        int info = -1;

        zcon3_(&n, a, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "zcon3_ zero-norm info");
        ASSERT_EQ_DBL(rcond, 0.0, 1.0e-12, "zcon3_ zero-norm rcond");
    }

    TEST_CASE("Complex diagonal matrix reciprocal condition is exact");
    {
        int n = 2;
        int lda = 2;
        double _Complex a[4] = {fb_test_zcon3_make(5.0, 12.0), fb_test_zcon3_make(0.0, 0.0),
                                fb_test_zcon3_make(0.0, 0.0), fb_test_zcon3_make(4.0, 0.0)};
        double anorm = 17.0;
        double rcond = 0.0;
        int info = -1;

        zcon3_(&n, a, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "zcon3_ diagonal info");
        ASSERT_EQ_DBL(rcond, 4.0 / 17.0, 1.0e-12, "zcon3_ diagonal rcond");
    }

    TEST_CASE("Singular complex matrix returns zero reciprocal condition");
    {
        int n = 2;
        int lda = 2;
        double _Complex a[4] = {fb_test_zcon3_make(0.0, 0.0), fb_test_zcon3_make(0.0, 0.0),
                                fb_test_zcon3_make(0.0, 0.0), fb_test_zcon3_make(2.0, 3.0)};
        double anorm = 5.0;
        double rcond = -1.0;
        int info = -1;

        zcon3_(&n, a, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "zcon3_ singular info");
        ASSERT_EQ_DBL(rcond, 0.0, 1.0e-12, "zcon3_ singular rcond");
    }

    TEST_CASE("invalid size null matrix and short lda report the documented errors");
    {
        int n = -1;
        int lda = 1;
        double anorm = 1.0;
        double rcond = -1.0;
        int info = 7;
        double _Complex a[4] = {fb_test_zcon3_make(1.0, 0.0), fb_test_zcon3_make(0.0, 0.0),
                                fb_test_zcon3_make(0.0, 0.0), fb_test_zcon3_make(1.0, 0.0)};

        zcon3_(&n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, -1, "zcon3_ negative n info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "zcon3_ negative n rcond reset");

        n = 2;
        lda = 2;
        rcond = -1.0;
        info = 7;
        zcon3_(&n, NULL, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, -2, "zcon3_ null matrix info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "zcon3_ null matrix rcond reset");

        lda = 1;
        rcond = -1.0;
        info = 7;
        zcon3_(&n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, -3, "zcon3_ short lda info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "zcon3_ short lda rcond reset");
    }

    TEST_CASE("underreported norm is clamped to a reciprocal condition of one");
    {
        int n = 2;
        int lda = 2;
        double _Complex a[4] = {fb_test_zcon3_make(5.0, 12.0), fb_test_zcon3_make(0.0, 0.0),
                                fb_test_zcon3_make(0.0, 0.0), fb_test_zcon3_make(4.0, 0.0)};
        double anorm = 0.5;
        double rcond = 0.0;
        int info = -1;

        zcon3_(&n, a, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "zcon3_ clamped info");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0e-12, "zcon3_ clamped rcond");
    }
}

int main(void) {
    srand(42);
    test_zcon3_basic();
    print_test_summary("zcon3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
