#include "../test_common.h"
#include <math.h>

extern void slaein_(int *rightv, int *noinit, int *n, float *h, int *ldh, float *wr, float *wi, float *vr, float *vi,
                    float *b, int *ldb, float *work, float *eps3, float *smlnum, float *bignum, int *info);

static float residual_norm_2x2_real(float *h, int ldh, float wr, float wi, const float *vr, const float *vi) {
    float rv0 = (h[0] * vr[0] + h[ldh] * vr[1]) - ((wr * vr[0]) - (wi * vi[0]));
    float iv0 = (h[0] * vi[0] + h[ldh] * vi[1]) - ((wr * vi[0]) + (wi * vr[0]));
    float rv1 = (h[1] * vr[0] + h[ldh + 1] * vr[1]) - ((wr * vr[1]) - (wi * vi[1]));
    float iv1 = (h[1] * vi[0] + h[ldh + 1] * vi[1]) - ((wr * vi[1]) + (wi * vr[1]));
    return fabsf(rv0) + fabsf(iv0) + fabsf(rv1) + fabsf(iv1);
}

static void test_slaein_basic(void) {
    TEST_SUITE("slaein_ basic");

    TEST_CASE("Rejects negative order");
    {
        int rightv = 1;
        int noinit = 1;
        int n = -1;
        int ldh = 1;
        int ldb = 1;
        int info = 0;
        float h[1] = {0.0F};
        float wr = 0.0F;
        float wi = 0.0F;
        float vr[1] = {9.0F};
        float vi[1] = {8.0F};
        float b[1] = {7.0F};
        float work[1] = {6.0F};
        float eps3 = 1.0E-6F;
        float smlnum = 1.0E-30F;
        float bignum = 1.0E30F;

        slaein_(&rightv, &noinit, &n, h, &ldh, &wr, &wi, vr, vi, b, &ldb, work, &eps3, &smlnum, &bignum, &info);

        ASSERT_EQ_INT(-3, info, "slaein_ reports invalid n");
        ASSERT_EQ_FLT(vr[0], 9.0F, 0.0F, "slaein_ leaves vr unchanged on invalid n");
        ASSERT_EQ_FLT(vi[0], 8.0F, 0.0F, "slaein_ leaves vi unchanged on invalid n");
    }

    TEST_CASE("Rejects undersized leading dimensions");
    {
        int rightv = 1;
        int noinit = 1;
        int n = 2;
        int ldh = 1;
        int ldb = 2;
        int info = 0;
        float h[4] = {2.0F, 0.0F, 0.0F, 5.0F};
        float wr = 2.0F;
        float wi = 0.0F;
        float vr[2] = {1.0F, 2.0F};
        float vi[2] = {3.0F, 4.0F};
        float b[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float work[2] = {0.0F, 0.0F};
        float eps3 = 1.0E-6F;
        float smlnum = 1.0E-30F;
        float bignum = 1.0E30F;

        slaein_(&rightv, &noinit, &n, h, &ldh, &wr, &wi, vr, vi, b, &ldb, work, &eps3, &smlnum, &bignum, &info);
        ASSERT_EQ_INT(-5, info, "slaein_ reports invalid ldh");

        ldh = 2;
        ldb = 1;
        info = 0;
        slaein_(&rightv, &noinit, &n, h, &ldh, &wr, &wi, vr, vi, b, &ldb, work, &eps3, &smlnum, &bignum, &info);
        ASSERT_EQ_INT(-11, info, "slaein_ reports invalid ldb");
    }

    TEST_CASE("1x1 real inverse iteration eigenvector");
    {
        int rightv = 1;
        int noinit = 1;
        int n = 1;
        int ldh = 1;
        int ldb = 1;
        int info = -1;
        float h[1] = {2.0F};
        float wr = 2.0F;
        float wi = 0.0F;
        float vr[1] = {0.0F};
        float vi[1] = {0.0F};
        float b[1] = {0.0F};
        float work[1] = {0.0F};
        float eps3 = 1.0E-6F;
        float smlnum = 1.0E-30F;
        float bignum = 1.0E30F;

        slaein_(&rightv, &noinit, &n, h, &ldh, &wr, &wi, vr, vi, b, &ldb, work, &eps3, &smlnum, &bignum, &info);

        ASSERT_EQ_INT(0, info, "slaein info");
        ASSERT_EQ_FLT(vr[0], 1.0F, 1.0e-7F, "eigenvector real part");
        ASSERT_EQ_FLT(vi[0], 0.0F, 1.0e-7F, "eigenvector imaginary part");
    }

    TEST_CASE("Finds the eigenvector for the second diagonal entry of a 2x2 matrix");
    {
        int rightv = 1;
        int noinit = 1;
        int n = 2;
        int ldh = 2;
        int ldb = 2;
        int info = -1;
        float h[4] = {2.0F, 0.0F, 0.0F, 5.0F};
        float wr = 5.0F;
        float wi = 0.0F;
        float vr[2] = {0.0F, 0.0F};
        float vi[2] = {0.0F, 0.0F};
        float b[4] = {11.0F, 12.0F, 13.0F, 14.0F};
        float work[2] = {21.0F, 22.0F};
        float eps3 = 1.0E-6F;
        float smlnum = 1.0E-30F;
        float bignum = 1.0E30F;

        slaein_(&rightv, &noinit, &n, h, &ldh, &wr, &wi, vr, vi, b, &ldb, work, &eps3, &smlnum, &bignum, &info);

        ASSERT_EQ_INT(0, info, "slaein_ succeeds for a diagonal 2x2 eigenproblem");
        ASSERT_TRUE(fabsf(vr[1]) > 0.5F, "slaein_ returns an eigenvector with nonzero second component");
        ASSERT_TRUE(fabsf(vr[0]) < 1.0e-4F, "slaein_ suppresses the first component for the second eigenvalue");
        ASSERT_EQ_FLT(vi[0], 0.0F, 1.0e-6F, "slaein_ keeps the first imaginary component zero");
        ASSERT_EQ_FLT(vi[1], 0.0F, 1.0e-6F, "slaein_ keeps the second imaginary component zero");
        ASSERT_EQ_FLT(residual_norm_2x2_real(h, ldh, wr, wi, vr, vi), 0.0F, 1.0e-4F,
                      "slaein_ returns a residual-free eigenvector for a diagonal matrix");
    }
}

int main(void) {
    srand(42);
    test_slaein_basic();
    print_test_summary("slaein_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
