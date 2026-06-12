/* Tests for dlakz_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlakz_(int *n, double *d, double *z, int *k, double *rho, double *dlamda, double *w);

static void test_dlakz_basic(void) {
    TEST_SUITE("dlakz_ basic");

    TEST_CASE("invalid k returns zero estimate");
    {
        int n = 3;
        int k = 0;
        double d[3] = {1.0, 2.0, 3.0};
        double z[3] = {4.0, 5.0, 6.0};
        double rho = 1.0;
        double dlamda = -1.0;
        double w[3] = {7.0, 8.0, 9.0};

        dlakz_(&n, d, z, &k, &rho, &dlamda, w);

        ASSERT_EQ_DBL(dlamda, 0.0, 0.0, "dlakz invalid k dlamda");
    }

    TEST_CASE("zero sum branch uses d_k plus delta and fills work vector");
    {
        int n = 3;
        int k = 2;
        double d[3] = {0.0, 2.0, 4.0};
        double z[3] = {1.0, 1.0, 1.0};
        double rho = 1.0;
        double dlamda = 0.0;
        double w[3] = {0.0, 0.0, 0.0};

        dlakz_(&n, d, z, &k, &rho, &dlamda, w);

        ASSERT_EQ_DBL(dlamda, 3.0, 0.0, "dlakz zero-sum dlamda");
        ASSERT_EQ_DBL(w[0], -0.3333333333333333, 1.0e-12, "dlakz zero-sum w0");
        ASSERT_EQ_DBL(w[1], -1.0, 1.0e-12, "dlakz zero-sum w1");
        ASSERT_EQ_DBL(w[2], 1.0, 1.0e-12, "dlakz zero-sum w2");
    }

    TEST_CASE("nonzero sum branch applies first-order correction");
    {
        int n = 3;
        int k = 2;
        double d[3] = {1.0, 3.0, 6.0};
        double z[3] = {1.0, 2.0, 1.0};
        double rho = 0.5;
        double dlamda = 0.0;
        double w[3] = {0.0, 0.0, 0.0};

        dlakz_(&n, d, z, &k, &rho, &dlamda, w);

        ASSERT_EQ_DBL(dlamda, 5.181818181818182, 1.0e-12, "dlakz corrected dlamda");
        ASSERT_EQ_DBL(w[0], -0.2391304347826087, 1.0e-12, "dlakz corrected w0");
        ASSERT_EQ_DBL(w[1], -0.9166666666666666, 1.0e-12, "dlakz corrected w1");
        ASSERT_EQ_DBL(w[2], 1.2222222222222223, 1.0e-12, "dlakz corrected w2");
    }
}

int main(void) {
    srand(42);
    test_dlakz_basic();
    print_test_summary("dlakz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
