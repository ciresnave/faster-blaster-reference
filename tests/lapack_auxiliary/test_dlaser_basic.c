/* Tests for dlaser_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlaser_(int *m, int *n, int *nb, int *j1, double *alpha, double *beta, double *y, int *ldy, double *lh, int *ldlh, double *wh, int *ldwh, double *wk, int *ldwk);

static void test_dlaser_basic(void) {
    TEST_SUITE("dlaser_ basic");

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
        double alpha[1] = {-7.0};
        double beta[1] = {-8.0};
        double y[3] = {9.0, 0.0, 4.0};
        double lh[1] = {0.0};
        double wh[1] = {0.0};
        double wk[1] = {0.0};

        dlaser_(&m, &n, &nb, &j1, alpha, beta, y, &ldy, lh, &ldlh, wh, &ldwh, wk, &ldwk);

        ASSERT_EQ_DBL(alpha[0], 0.0, 0.0, "dlaser stores alpha from y(2,1)");
        ASSERT_EQ_DBL(beta[0], 4.0, 1.0e-12, "dlaser computes beta from the column norm");
        ASSERT_EQ_DBL(y[0], 9.0, 0.0, "dlaser leaves y0 unchanged");
        ASSERT_EQ_DBL(y[1], 0.0, 0.0, "dlaser leaves alpha entry unchanged");
        ASSERT_EQ_DBL(y[2], -1.0, 1.0e-12, "dlaser scales the trailing entry");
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
        double alpha[1] = {5.0};
        double beta[1] = {6.0};
        double y[2] = {7.0, 8.0};
        double lh[1] = {0.0};
        double wh[1] = {0.0};
        double wk[1] = {0.0};

        dlaser_(&m, &n, &nb, &j1, alpha, beta, y, &ldy, lh, &ldlh, wh, &ldwh, wk, &ldwk);

        ASSERT_EQ_DBL(alpha[0], 5.0, 0.0, "dlaser quick return alpha");
        ASSERT_EQ_DBL(beta[0], 6.0, 0.0, "dlaser quick return beta");
        ASSERT_EQ_DBL(y[0], 7.0, 0.0, "dlaser quick return y0");
        ASSERT_EQ_DBL(y[1], 8.0, 0.0, "dlaser quick return y1");
    }
}

int main(void) {
    srand(42);
    test_dlaser_basic();
    print_test_summary("dlaser_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
