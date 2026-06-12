/* Tests for scon2_ */
#include "../test_common.h"

extern void scon2_(int *n, float *a, int *lda, float *anorm, float *rcond, int *info);

static void test_scon2_basic(void) {
    TEST_SUITE("scon2_ basic");

    TEST_CASE("Quick return for n=0");
    {
        int n = 0;
        int lda = 1;
        float anorm = 0.0F;
        float rcond = -1.0F;
        int info = -1;

        scon2_(&n, NULL, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "scon2_ quick return info");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-6F, "scon2_ quick return rcond");
    }

    TEST_CASE("Zero supplied norm returns zero reciprocal condition");
    {
        int n = 2;
        int lda = 2;
        float a[4] = {1.0F, 0.0F, 0.0F, 2.0F};
        float anorm = 0.0F;
        float rcond = -1.0F;
        int info = -1;

        scon2_(&n, a, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "scon2_ zero-norm info");
        ASSERT_EQ_FLT(rcond, 0.0F, 1.0e-6F, "scon2_ zero-norm rcond");
    }

    TEST_CASE("Diagonal matrix reciprocal condition is exact");
    {
        int n = 2;
        int lda = 2;
        float a[4] = {4.0F, 0.0F, 0.0F, 1.0F};
        float anorm = 4.0F;
        float rcond = 0.0F;
        int info = -1;

        scon2_(&n, a, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "scon2_ diagonal info");
        ASSERT_EQ_FLT(rcond, 0.25F, 1.0e-5F, "scon2_ diagonal rcond");
    }

    TEST_CASE("Singular matrix returns zero reciprocal condition");
    {
        int n = 2;
        int lda = 2;
        float a[4] = {4.0F, 0.0F, 0.0F, 0.0F};
        float anorm = 4.0F;
        float rcond = -1.0F;
        int info = -1;

        scon2_(&n, a, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "scon2_ singular info");
        ASSERT_EQ_FLT(rcond, 0.0F, 1.0e-6F, "scon2_ singular rcond");
    }

    TEST_CASE("invalid size null matrix and short lda report the documented errors");
    {
        int n = -1;
        int lda = 1;
        float anorm = 1.0F;
        float rcond = -1.0F;
        int info = 7;
        float a[4] = {1.0F, 0.0F, 0.0F, 1.0F};

        scon2_(&n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, -1, "scon2_ negative n info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "scon2_ negative n rcond reset");

        n = 2;
        lda = 2;
        rcond = -1.0F;
        info = 7;
        scon2_(&n, NULL, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, -2, "scon2_ null matrix info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "scon2_ null matrix rcond reset");

        lda = 1;
        rcond = -1.0F;
        info = 7;
        scon2_(&n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, -3, "scon2_ short lda info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "scon2_ short lda rcond reset");
    }

    TEST_CASE("underreported norm is clamped to a reciprocal condition of one");
    {
        int n = 2;
        int lda = 2;
        float a[4] = {4.0F, 0.0F, 0.0F, 1.0F};
        float anorm = 0.125F;
        float rcond = 0.0F;
        int info = -1;

        scon2_(&n, a, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "scon2_ clamped info");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-6F, "scon2_ clamped rcond");
    }
}

int main(void) {
    srand(42);
    test_scon2_basic();
    print_test_summary("scon2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
