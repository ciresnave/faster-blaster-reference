/* Tests for ccon2_ */
#include "../test_common.h"

extern void ccon2_(int *n, float _Complex *a, int *lda, float *anorm, float *rcond, int *info);

static float _Complex fb_test_ccon2_make(float real_part, float imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static void test_ccon2_basic(void) {
    TEST_SUITE("ccon2_ basic");

    TEST_CASE("Quick return for n=0");
    {
        int n = 0;
        int lda = 1;
        float anorm = 0.0F;
        float rcond = -1.0F;
        int info = -1;

        ccon2_(&n, NULL, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "ccon2_ quick return info");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-6F, "ccon2_ quick return rcond");
    }

    TEST_CASE("Zero supplied norm returns zero reciprocal condition");
    {
        int n = 2;
        int lda = 2;
        float _Complex a[4] = {fb_test_ccon2_make(1.0F, 0.0F), fb_test_ccon2_make(0.0F, 0.0F),
                               fb_test_ccon2_make(0.0F, 0.0F), fb_test_ccon2_make(2.0F, 0.0F)};
        float anorm = 0.0F;
        float rcond = -1.0F;
        int info = -1;

        ccon2_(&n, a, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "ccon2_ zero-norm info");
        ASSERT_EQ_FLT(rcond, 0.0F, 1.0e-6F, "ccon2_ zero-norm rcond");
    }

    TEST_CASE("Complex diagonal matrix reciprocal condition is exact");
    {
        int n = 2;
        int lda = 2;
        float _Complex a[4] = {fb_test_ccon2_make(3.0F, 4.0F), fb_test_ccon2_make(0.0F, 0.0F),
                               fb_test_ccon2_make(0.0F, 0.0F), fb_test_ccon2_make(2.0F, 0.0F)};
        float anorm = 5.0F;
        float rcond = 0.0F;
        int info = -1;

        ccon2_(&n, a, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "ccon2_ diagonal info");
        ASSERT_EQ_FLT(rcond, 0.4F, 1.0e-5F, "ccon2_ diagonal rcond");
    }

    TEST_CASE("Singular complex matrix returns zero reciprocal condition");
    {
        int n = 2;
        int lda = 2;
        float _Complex a[4] = {fb_test_ccon2_make(0.0F, 0.0F), fb_test_ccon2_make(0.0F, 0.0F),
                               fb_test_ccon2_make(0.0F, 0.0F), fb_test_ccon2_make(1.0F, -1.0F)};
        float anorm = 1.4142135624F;
        float rcond = -1.0F;
        int info = -1;

        ccon2_(&n, a, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "ccon2_ singular info");
        ASSERT_EQ_FLT(rcond, 0.0F, 1.0e-6F, "ccon2_ singular rcond");
    }

    TEST_CASE("invalid size null matrix and short lda report the documented errors");
    {
        int n = -1;
        int lda = 1;
        float anorm = 1.0F;
        float rcond = -1.0F;
        int info = 7;
        float _Complex a[4] = {fb_test_ccon2_make(1.0F, 0.0F), fb_test_ccon2_make(0.0F, 0.0F),
                               fb_test_ccon2_make(0.0F, 0.0F), fb_test_ccon2_make(1.0F, 0.0F)};

        ccon2_(&n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, -1, "ccon2_ negative n info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "ccon2_ negative n rcond reset");

        n = 2;
        lda = 2;
        rcond = -1.0F;
        info = 7;
        ccon2_(&n, NULL, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, -2, "ccon2_ null matrix info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "ccon2_ null matrix rcond reset");

        lda = 1;
        rcond = -1.0F;
        info = 7;
        ccon2_(&n, a, &lda, &anorm, &rcond, &info);
        ASSERT_EQ_INT(info, -3, "ccon2_ short lda info");
        ASSERT_EQ_FLT(rcond, 0.0F, 0.0F, "ccon2_ short lda rcond reset");
    }

    TEST_CASE("underreported norm is clamped to a reciprocal condition of one");
    {
        int n = 2;
        int lda = 2;
        float _Complex a[4] = {fb_test_ccon2_make(3.0F, 4.0F), fb_test_ccon2_make(0.0F, 0.0F),
                               fb_test_ccon2_make(0.0F, 0.0F), fb_test_ccon2_make(2.0F, 0.0F)};
        float anorm = 0.125F;
        float rcond = 0.0F;
        int info = -1;

        ccon2_(&n, a, &lda, &anorm, &rcond, &info);

        ASSERT_EQ_INT(info, 0, "ccon2_ clamped info");
        ASSERT_EQ_FLT(rcond, 1.0F, 1.0e-6F, "ccon2_ clamped rcond");
    }
}

int main(void) {
    srand(42);
    test_ccon2_basic();
    print_test_summary("ccon2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
