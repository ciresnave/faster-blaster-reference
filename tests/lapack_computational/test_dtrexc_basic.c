/* Deterministic tests for dtrexc_. */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static void test_dtrexc_basic(void) {
    TEST_SUITE("dtrexc_ basic");

    TEST_CASE("Rejects invalid arguments");
    {
        char compq = 'X';
        int n = 0;
        int ldt = 1;
        int ldq = 1;
        int ifst = 1;
        int ilst = 1;
        int info = 0;
        double t[1] = {0.0};
        double q[1] = {0.0};
        double work[1] = {0.0};

        dtrexc_(&compq, &n, t, &ldt, q, &ldq, &ifst, &ilst, work, &info);
        ASSERT_EQ_INT(info, -1, "dtrexc_ rejects invalid compq");

        compq = 'N';
        n = -1;
        info = 0;
        dtrexc_(&compq, &n, t, &ldt, q, &ldq, &ifst, &ilst, work, &info);
        ASSERT_EQ_INT(info, -2, "dtrexc_ rejects negative n");
    }

    TEST_CASE("1x1 no-op leaves Schur form unchanged");
    {
        char compq = 'N';
        int n = 1;
        int ldt = 1;
        int ldq = 1;
        int ifst = 1;
        int ilst = 1;
        int info = -1;
        double t[1] = {3.0};
        double q[1] = {1.0};
        double work[1] = {0.0};

        dtrexc_(&compq, &n, t, &ldt, q, &ldq, &ifst, &ilst, work, &info);
        ASSERT_EQ_INT(info, 0, "dtrexc_ accepts 1x1 no-op case");
        ASSERT_EQ_DBL(t[0], 3.0, 1.0e-12, "dtrexc_ leaves 1x1 Schur form unchanged");
    }

    TEST_CASE("2x2 diagonal case swaps adjacent 1x1 blocks");
    {
        char compq = 'N';
        int n = 2;
        int ldt = 2;
        int ldq = 2;
        int ifst = 1;
        int ilst = 2;
        int info = -1;
        double t[4] = {1.0, 0.0, 0.0, 2.0};
        double q[4] = {1.0, 0.0, 0.0, 1.0};
        double work[2] = {0.0, 0.0};

        dtrexc_(&compq, &n, t, &ldt, q, &ldq, &ifst, &ilst, work, &info);
        ASSERT_EQ_INT(info, 0, "dtrexc_ accepts 2x2 diagonal reorder case");
        ASSERT_EQ_DBL(t[0], 2.0, 1.0e-12, "dtrexc_ moves second block to the top-left");
        ASSERT_EQ_DBL(t[3], 1.0, 1.0e-12, "dtrexc_ moves first block to the bottom-right");
    }
}

int main(void) {
    srand(42);
    test_dtrexc_basic();
    print_test_summary("dtrexc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
