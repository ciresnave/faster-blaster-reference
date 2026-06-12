/* Tests for scon3_ */
#include "../test_common.h"

extern void scon3_(int *n, float *a, int *lda, float *anorm, float *rcond, int *info);

static void test_scon3_basic(void) {
    TEST_SUITE("scon3_ basic");

    TEST_CASE("Quick return for n=0");
    {
        int n = 0;
        int lda = 1;
        float anorm = 0.0F;
        float rcond = -1.0F;
        int info = -1;

        scon3_(&n, NULL, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "scon3_ quick return info");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-6F, "scon3_ quick return rcond");
    }

    TEST_CASE("Zero supplied norm returns zero reciprocal condition");
    {
        int n = 2;
        int lda = 2;
        float a[4] = {1.0F, 0.0F, 0.0F, 2.0F};
        float anorm = 0.0F;
        float rcond = -1.0F;
        int info = -1;

        scon3_(&n, a, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "scon3_ zero-norm info");
        ASSERT_EQ_FLT(rcond, 0.0F, 1.0e-6F, "scon3_ zero-norm rcond");
    }

    TEST_CASE("Diagonal matrix reciprocal condition is exact");
    {
        int n = 2;
        int lda = 2;
        float a[4] = {4.0F, 0.0F, 0.0F, 1.0F};
        float anorm = 4.0F;
        float rcond = 0.0F;
        int info = -1;

        scon3_(&n, a, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "scon3_ diagonal info");
        ASSERT_EQ_FLT(rcond, 0.25F, 1.0e-6F, "scon3_ diagonal rcond");
    }

    TEST_CASE("Singular matrix returns zero reciprocal condition");
    {
        int n = 2;
        int lda = 2;
        float a[4] = {4.0F, 0.0F, 0.0F, 0.0F};
        float anorm = 4.0F;
        float rcond = -1.0F;
        int info = -1;

        scon3_(&n, a, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "scon3_ singular info");
        ASSERT_EQ_FLT(rcond, 0.0F, 1.0e-6F, "scon3_ singular rcond");
    }

    TEST_CASE("invalid size null matrix and short lda report the documented errors");
    {
        int n = -1;
        int lda = 1;
        float anorm = 1.0F;
        float rcond = -1.0F;
        int info = 7;
        float a[4] = {1.0F, 0.0F, 0.0F, 1.0F};

        scon3_(&n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, -1, "scon3_ negative n info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "scon3_ negative n rcond reset");

        n = 2;
        lda = 2;
        rcond = -1.0F;
        info = 7;
        scon3_(&n, NULL, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, -2, "scon3_ null matrix info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "scon3_ null matrix rcond reset");

        lda = 1;
        rcond = -1.0F;
        info = 7;
        scon3_(&n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, -3, "scon3_ short lda info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "scon3_ short lda rcond reset");
    }

    TEST_CASE("underreported norm is clamped to a reciprocal condition of one");
    {
        int n = 2;
        int lda = 2;
        float a[4] = {4.0F, 0.0F, 0.0F, 1.0F};
        float anorm = 0.125F;
        float rcond = 0.0F;
        int info = -1;

        scon3_(&n, a, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "scon3_ clamped info");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-6F, "scon3_ clamped rcond");
    }
}

int main(void) {
    srand(42);
    test_scon3_basic();
    print_test_summary("scon3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
