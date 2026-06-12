/* Tests for slaser_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slaser_(int *m, int *n, int *nb, int *j1, float *alpha, float *beta, float *y, int *ldy, float *lh, int *ldlh, float *wh, int *ldwh, float *wk, int *ldwk);

static void test_slaser_basic(void) {
    TEST_SUITE("slaser_ basic");

    TEST_CASE("Processes one active column and scales the trailing entry");
    {
        int m = 3;
        int n = 1;
        int nb = 1;
        int j1 = 0;
        int ldy = 3;
        int ldlh = 1;
        int ldwh = 1;
        int ldwk = 1;
        float alpha[1] = {-7.0F};
        float beta[1] = {-8.0F};
        float y[3] = {9.0F, 0.0F, 4.0F};
        float lh[1] = {0.0F};
        float wh[1] = {0.0F};
        float wk[1] = {0.0F};

        slaser_(&m, &n, &nb, &j1, alpha, beta, y, &ldy, lh, &ldlh, wh, &ldwh, wk, &ldwk);

        ASSERT_EQ_FLT(alpha[0], 0.0F, 0.0F, "slaser stores alpha from y(2,1)");
        ASSERT_EQ_FLT(beta[0], 4.0F, 1.0e-6F, "slaser computes beta from the column norm");
        ASSERT_EQ_FLT(y[0], 9.0F, 0.0F, "slaser leaves y0 unchanged");
        ASSERT_EQ_FLT(y[1], 0.0F, 0.0F, "slaser leaves alpha entry unchanged");
        ASSERT_EQ_FLT(y[2], -1.0F, 1.0e-6F, "slaser scales the trailing entry");
    }

    TEST_CASE("Nonpositive dimensions leave outputs unchanged");
    {
        int m = 0;
        int n = 1;
        int nb = 1;
        int j1 = 0;
        int ldy = 1;
        int ldlh = 1;
        int ldwh = 1;
        int ldwk = 1;
        float alpha[1] = {5.0F};
        float beta[1] = {6.0F};
        float y[2] = {7.0F, 8.0F};
        float lh[1] = {0.0F};
        float wh[1] = {0.0F};
        float wk[1] = {0.0F};

        slaser_(&m, &n, &nb, &j1, alpha, beta, y, &ldy, lh, &ldlh, wh, &ldwh, wk, &ldwk);

        ASSERT_EQ_FLT(alpha[0], 5.0F, 0.0F, "slaser quick return alpha");
        ASSERT_EQ_FLT(beta[0], 6.0F, 0.0F, "slaser quick return beta");
        ASSERT_EQ_FLT(y[0], 7.0F, 0.0F, "slaser quick return y0");
        ASSERT_EQ_FLT(y[1], 8.0F, 0.0F, "slaser quick return y1");
    }
}

int main(void) {
    srand(42);
    test_slaser_basic();
    print_test_summary("slaser_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
