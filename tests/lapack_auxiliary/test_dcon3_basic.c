/* Tests for dcon3_ */
#include "../test_common.h"

extern void dcon3_(int *n, double *a, int *lda, double *anorm, double *rcond, int *info);

static void test_dcon3_basic(void) {
    TEST_SUITE("dcon3_ basic");

    TEST_CASE("Quick return for n=0");
    {
        int n = 0;
        int lda = 1;
        double anorm = 0.0;
        double rcond = -1.0;
        int info = -1;

        dcon3_(&n, NULL, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "dcon3_ quick return info");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0e-12, "dcon3_ quick return rcond");
    }

    TEST_CASE("Zero supplied norm returns zero reciprocal condition");
    {
        int n = 2;
        int lda = 2;
        double a[4] = {1.0, 0.0, 0.0, 2.0};
        double anorm = 0.0;
        double rcond = -1.0;
        int info = -1;

        dcon3_(&n, a, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "dcon3_ zero-norm info");
        ASSERT_EQ_DBL(rcond, 0.0, 1.0e-12, "dcon3_ zero-norm rcond");
    }

    TEST_CASE("Diagonal matrix reciprocal condition is exact");
    {
        int n = 2;
        int lda = 2;
        double a[4] = {9.0, 0.0, 0.0, 3.0};
        double anorm = 9.0;
        double rcond = 0.0;
        int info = -1;

        dcon3_(&n, a, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "dcon3_ diagonal info");
        ASSERT_EQ_DBL(rcond, 1.0 / 3.0, 1.0e-12, "dcon3_ diagonal rcond");
    }

    TEST_CASE("Singular matrix returns zero reciprocal condition");
    {
        int n = 2;
        int lda = 2;
        double a[4] = {5.0, 0.0, 0.0, 0.0};
        double anorm = 5.0;
        double rcond = -1.0;
        int info = -1;

        dcon3_(&n, a, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "dcon3_ singular info");
        ASSERT_EQ_DBL(rcond, 0.0, 1.0e-12, "dcon3_ singular rcond");
    }

    TEST_CASE("invalid size null matrix and short lda report the documented errors");
    {
        int n = -1;
        int lda = 1;
        double anorm = 1.0;
        double rcond = -1.0;
        int info = 7;
        double a[4] = {1.0, 0.0, 0.0, 1.0};

        dcon3_(&n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, -1, "dcon3_ negative n info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "dcon3_ negative n rcond reset");

        n = 2;
        lda = 2;
        rcond = -1.0;
        info = 7;
        dcon3_(&n, NULL, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, -2, "dcon3_ null matrix info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "dcon3_ null matrix rcond reset");

        lda = 1;
        rcond = -1.0;
        info = 7;
        dcon3_(&n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, -3, "dcon3_ short lda info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "dcon3_ short lda rcond reset");
    }

    TEST_CASE("underreported norm is clamped to a reciprocal condition of one");
    {
        int n = 2;
        int lda = 2;
        double a[4] = {9.0, 0.0, 0.0, 3.0};
        double anorm = 0.25;
        double rcond = 0.0;
        int info = -1;

        dcon3_(&n, a, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "dcon3_ clamped info");
        ASSERT_EQ_DBL(rcond, 1.0, 1.0e-12, "dcon3_ clamped rcond");
    }
}

int main(void) {
    srand(42);
    test_dcon3_basic();
    print_test_summary("dcon3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
