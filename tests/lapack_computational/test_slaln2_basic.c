/* Test for slaln2_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slaln2_(int *ltrans, int *na, int *nw, float *smin, float *ca, float *a, int *lda, float *d1, float *d2,
                    float *b, int *ldb, float *wr, float *wi, float *x, int *ldx, float *scale, float *xnorm,
                    int *info);

static void test_slaln2_basic(void) {
    TEST_SUITE("slaln2_ basic");

    TEST_CASE("Real 1x1 system solve");
    {
        int ltrans = 0;
        int na = 1;
        int nw = 1;
        int lda = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        float smin = 1.0e-5f;
        float ca = 1.0f;
        float a[1] = {2.0f};
        float d1 = 1.0f;
        float d2 = 0.0f;
        float b[1] = {3.0f};
        float wr = 1.0f;
        float wi = 0.0f;
        float x[1] = {0.0f};
        float scale = 0.0f;
        float xnorm = 0.0f;

        slaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);

        ASSERT_EQ_INT(0, info, "slaln2 info");
        ASSERT_EQ_FLT(scale, 1.0f, 1.0e-7f, "scale");
        ASSERT_EQ_FLT(x[0], 3.0f, 1.0e-6f, "solution");
        ASSERT_EQ_FLT(xnorm, 3.0f, 1.0e-6f, "xnorm");
    }

    TEST_CASE("Real 1x1 singular coefficient is clamped to SMIN");
    {
        int ltrans = 0;
        int na = 1;
        int nw = 1;
        int lda = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        float smin = 0.25f;
        float ca = 1.0f;
        float a[1] = {1.0f};
        float d1 = 1.0f;
        float d2 = 0.0f;
        float b[1] = {2.0f};
        float wr = 1.0f;
        float wi = 0.0f;
        float x[1] = {0.0f};
        float scale = 0.0f;
        float xnorm = 0.0f;

        slaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);

        ASSERT_EQ_INT(1, info, "slaln2 smin clamp info");
        ASSERT_EQ_FLT(scale, 1.0f, 1.0e-7f, "slaln2 smin clamp scale");
        ASSERT_EQ_FLT(x[0], 8.0f, 1.0e-6f, "slaln2 smin clamp solution");
        ASSERT_EQ_FLT(xnorm, 8.0f, 1.0e-6f, "slaln2 smin clamp xnorm");
    }

    TEST_CASE("Complex 1x1 system solve");
    {
        int ltrans = 0;
        int na = 1;
        int nw = 2;
        int lda = 1;
        int ldb = 1;
        int ldx = 1;
        int info = -1;
        float smin = 1.0e-5f;
        float ca = 1.0f;
        float a[1] = {2.0f};
        float d1 = 1.0f;
        float d2 = 0.0f;
        float b[2] = {3.0f, 0.0f};
        float wr = 1.0f;
        float wi = 1.0f;
        float x[2] = {0.0f, 0.0f};
        float scale = 0.0f;
        float xnorm = 0.0f;

        slaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);

        ASSERT_EQ_INT(0, info, "slaln2 complex 1x1 info");
        ASSERT_EQ_FLT(scale, 1.0f, 1.0e-7f, "slaln2 complex 1x1 scale");
        ASSERT_EQ_FLT(x[0], 1.5f, 1.0e-6f, "slaln2 complex 1x1 real");
        ASSERT_EQ_FLT(x[1], 1.5f, 1.0e-6f, "slaln2 complex 1x1 imag");
        ASSERT_EQ_FLT(xnorm, 3.0f, 1.0e-6f, "slaln2 complex 1x1 xnorm");
    }

    TEST_CASE("Real 2x2 non-transpose system solve");
    {
        int ltrans = 0;
        int na = 2;
        int nw = 1;
        int lda = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        float smin = 1.0e-5f;
        float ca = 1.0f;
        float a[4] = {2.0f, 0.0f, 1.0f, 3.0f};
        float d1 = 0.0f;
        float d2 = 0.0f;
        float b[2] = {5.0f, 6.0f};
        float wr = 0.0f;
        float wi = 0.0f;
        float x[2] = {0.0f, 0.0f};
        float scale = 0.0f;
        float xnorm = 0.0f;

        slaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);

        ASSERT_EQ_INT(0, info, "slaln2 2x2 info");
        ASSERT_EQ_FLT(scale, 1.0f, 1.0e-7f, "slaln2 2x2 scale");
        ASSERT_EQ_FLT(x[0], 1.5f, 1.0e-6f, "slaln2 2x2 x1");
        ASSERT_EQ_FLT(x[1], 2.0f, 1.0e-6f, "slaln2 2x2 x2");
        ASSERT_EQ_FLT(xnorm, 2.0f, 1.0e-6f, "slaln2 2x2 xnorm");
    }

    TEST_CASE("Real 2x2 transpose system solve");
    {
        int ltrans = 1;
        int na = 2;
        int nw = 1;
        int lda = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        float smin = 1.0e-5f;
        float ca = 1.0f;
        float a[4] = {2.0f, 0.0f, 1.0f, 3.0f};
        float d1 = 0.0f;
        float d2 = 0.0f;
        float b[2] = {4.0f, 11.0f};
        float wr = 0.0f;
        float wi = 0.0f;
        float x[2] = {0.0f, 0.0f};
        float scale = 0.0f;
        float xnorm = 0.0f;

        slaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);

        ASSERT_EQ_INT(0, info, "slaln2 transpose info");
        ASSERT_EQ_FLT(scale, 1.0f, 1.0e-7f, "slaln2 transpose scale");
        ASSERT_EQ_FLT(x[0], 2.0f, 1.0e-6f, "slaln2 transpose x1");
        ASSERT_EQ_FLT(x[1], 3.0f, 1.0e-6f, "slaln2 transpose x2");
        ASSERT_EQ_FLT(xnorm, 3.0f, 1.0e-6f, "slaln2 transpose xnorm");
    }

    TEST_CASE("Complex 2x2 non-transpose system solve");
    {
        int ltrans = 0;
        int na = 2;
        int nw = 2;
        int lda = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        float smin = 1.0e-5f;
        float ca = 1.0f;
        float a[4] = {2.0f, 0.0f, 0.0f, 3.0f};
        float d1 = 1.0f;
        float d2 = 1.0f;
        float b[4] = {2.0f, 4.0f, 1.0f, -2.0f};
        float wr = 1.0f;
        float wi = 1.0f;
        float x[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        float scale = 0.0f;
        float xnorm = 0.0f;

        slaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);

        ASSERT_EQ_INT(0, info, "slaln2 complex 2x2 info");
        ASSERT_EQ_FLT(scale, 1.0f, 1.0e-7f, "slaln2 complex 2x2 scale");
        ASSERT_EQ_FLT(x[0], 0.5f, 1.0e-6f, "slaln2 complex 2x2 x1 real");
        ASSERT_EQ_FLT(x[1], 2.0f, 1.0e-6f, "slaln2 complex 2x2 x2 real");
        ASSERT_EQ_FLT(x[2], 1.5f, 1.0e-6f, "slaln2 complex 2x2 x1 imag");
        ASSERT_EQ_FLT(x[3], 0.0f, 1.0e-6f, "slaln2 complex 2x2 x2 imag");
        ASSERT_EQ_FLT(xnorm, 2.0f, 1.0e-6f, "slaln2 complex 2x2 xnorm");
    }

    TEST_CASE("Invalid NA reports argument error");
    {
        int ltrans = 0;
        int na = 3;
        int nw = 1;
        int lda = 3;
        int ldb = 3;
        int ldx = 3;
        int info = 0;
        float smin = 1.0e-5f;
        float ca = 1.0f;
        float a[9] = {0.0f};
        float d1 = 0.0f;
        float d2 = 0.0f;
        float b[3] = {0.0f, 0.0f, 0.0f};
        float wr = 0.0f;
        float wi = 0.0f;
        float x[3] = {0.0f, 0.0f, 0.0f};
        float scale = 0.0f;
        float xnorm = 0.0f;

        slaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);

        ASSERT_EQ_INT(-2, info, "slaln2 invalid na info");
    }

    TEST_CASE("Invalid NW, LDA, LDB, and LDX report argument errors");
    {
        int ltrans = 0;
        int na = 1;
        int nw = 0;
        int lda = 1;
        int ldb = 1;
        int ldx = 1;
        int info = 0;
        float smin = 1.0e-5f;
        float ca = 1.0f;
        float a[4] = {2.0f, 0.0f, 1.0f, 3.0f};
        float d1 = 0.0f;
        float d2 = 0.0f;
        float b[4] = {5.0f, 6.0f, 0.0f, 0.0f};
        float wr = 0.0f;
        float wi = 0.0f;
        float x[4] = {0.0f, 0.0f, 0.0f, 0.0f};
        float scale = 0.0f;
        float xnorm = 0.0f;

        slaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);
        ASSERT_EQ_INT(-3, info, "slaln2 invalid nw info");

        na = 2;
        nw = 1;
        lda = 1;
        info = 0;
        slaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);
        ASSERT_EQ_INT(-6, info, "slaln2 invalid lda info");

        lda = 2;
        ldb = 1;
        info = 0;
        slaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);
        ASSERT_EQ_INT(-9, info, "slaln2 invalid ldb info");

        ldb = 2;
        ldx = 1;
        info = 0;
        slaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);
        ASSERT_EQ_INT(-12, info, "slaln2 invalid ldx info");
    }

    TEST_CASE("Zero-size problem preserves output and reports empty norm");
    {
        int ltrans = 0;
        int na = 0;
        int nw = 2;
        int lda = 0;
        int ldb = 0;
        int ldx = 1;
        int info = -1;
        float smin = 1.0e-5f;
        float ca = 1.0f;
        float a[1] = {9.0f};
        float d1 = 0.0f;
        float d2 = 0.0f;
        float b[1] = {7.0f};
        float wr = 0.0f;
        float wi = 0.0f;
        float x[2] = {11.0f, 13.0f};
        float scale = 0.0f;
        float xnorm = -1.0f;

        slaln2_(&ltrans, &na, &nw, &smin, &ca, a, &lda, &d1, &d2, b, &ldb, &wr, &wi, x, &ldx, &scale, &xnorm, &info);

        ASSERT_EQ_INT(0, info, "slaln2 zero-size info");
        ASSERT_EQ_FLT(scale, 1.0f, 1.0e-7f, "slaln2 zero-size scale");
        ASSERT_EQ_FLT(xnorm, 0.0f, 1.0e-7f, "slaln2 zero-size xnorm");
        ASSERT_EQ_FLT(x[0], 11.0f, 1.0e-6f, "slaln2 zero-size x0");
        ASSERT_EQ_FLT(x[1], 13.0f, 1.0e-6f, "slaln2 zero-size x1");
    }
}

int main(void) {
    srand(42);
    test_slaln2_basic();
    print_test_summary("slaln2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
