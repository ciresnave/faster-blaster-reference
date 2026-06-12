#include "../test_common.h"

extern void dlaexc_(int *wantq, int *n, double *t, int *ldt, double *q, int *ldq, int *j1, int *n1, int *n2,
                    double *work, int *info);

static void test_dlaexc_basic(void) {
    TEST_SUITE("dlaexc_ basic");

    TEST_CASE("Swaps adjacent 1x1 real Schur blocks");
    {
        int wantq = 1;
        int n = 2;
        int ldt = 2;
        int ldq = 2;
        int j1 = 1;
        int n1 = 1;
        int n2 = 1;
        int info = -1;
        double t[4] = {1.0, 0.0, 5.0, 3.0};
        double q[4] = {1.0, 0.0, 0.0, 1.0};
        double work[1] = {0.0};

        dlaexc_(&wantq, &n, t, &ldt, q, &ldq, &j1, &n1, &n2, work, &info);

        ASSERT_EQ_INT(0, info, "dlaexc info");
        ASSERT_EQ_DBL(t[0], 3.0, 1.0e-12, "first diagonal swapped");
        ASSERT_EQ_DBL(t[3], 1.0, 1.0e-12, "second diagonal swapped");
        ASSERT_EQ_DBL(t[1], 0.0, 1.0e-12, "subdiagonal cleared");
        ASSERT_TRUE(fabs(q[0] - 1.0) > 1.0e-12, "dlaexc_ updates Q during a nontrivial swap");
        ASSERT_EQ_DBL((q[0] * q[0]) + (q[1] * q[1]), 1.0, 1.0e-12, "dlaexc_ keeps Q column 0 normalized");
        ASSERT_EQ_DBL((q[2] * q[2]) + (q[3] * q[3]), 1.0, 1.0e-12, "dlaexc_ keeps Q column 1 normalized");
    }

    TEST_CASE("Directly swaps diagonal entries when the superdiagonal is zero");
    {
        int wantq = 1;
        int n = 2;
        int ldt = 2;
        int ldq = 2;
        int j1 = 1;
        int n1 = 1;
        int n2 = 1;
        int info = -1;
        double t[4] = {1.0, 0.0, 0.0, 3.0};
        double q[4] = {1.0, 0.0, 0.0, 1.0};
        double work[1] = {123.0};
        const double expected_q[4] = {1.0, 0.0, 0.0, 1.0};

        dlaexc_(&wantq, &n, t, &ldt, q, &ldq, &j1, &n1, &n2, work, &info);

        ASSERT_EQ_INT(0, info, "dlaexc_ succeeds when only a direct swap is needed");
        ASSERT_EQ_DBL(t[0], 3.0, 1.0e-12, "dlaexc_ swaps the first diagonal entry directly");
        ASSERT_EQ_DBL(t[3], 1.0, 1.0e-12, "dlaexc_ swaps the second diagonal entry directly");
        ASSERT_EQ_DBL(t[1], 0.0, 0.0, "dlaexc_ preserves the exact zero subdiagonal");
        ASSERT_TRUE(compare_double_array_ieee(q, expected_q, 4, 0.0), "dlaexc_ leaves Q unchanged without a rotation");
    }

    TEST_CASE("Leaves identical adjacent blocks unchanged");
    {
        int wantq = 1;
        int n = 2;
        int ldt = 2;
        int ldq = 2;
        int j1 = 1;
        int n1 = 1;
        int n2 = 1;
        int info = -1;
        double t[4] = {2.0, 0.0, 0.0, 2.0};
        double q[4] = {1.0, 0.0, 0.0, 1.0};
        double work[1] = {0.0};
        const double expected_t[4] = {2.0, 0.0, 0.0, 2.0};
        const double expected_q[4] = {1.0, 0.0, 0.0, 1.0};

        dlaexc_(&wantq, &n, t, &ldt, q, &ldq, &j1, &n1, &n2, work, &info);

        ASSERT_EQ_INT(0, info, "dlaexc_ treats identical blocks as a no-op");
        ASSERT_TRUE(compare_double_array_ieee(t, expected_t, 4, 0.0),
                    "dlaexc_ leaves T unchanged for identical blocks");
        ASSERT_TRUE(compare_double_array_ieee(q, expected_q, 4, 0.0),
                    "dlaexc_ leaves Q unchanged for identical blocks");
    }

    TEST_CASE("Leaves inputs unchanged when j1 is already at the last block");
    {
        int wantq = 1;
        int n = 2;
        int ldt = 2;
        int ldq = 2;
        int j1 = 2;
        int n1 = 1;
        int n2 = 1;
        int info = -1;
        double t[4] = {1.0, 0.0, 5.0, 3.0};
        double q[4] = {1.0, 0.0, 0.0, 1.0};
        double work[1] = {0.0};
        const double expected_t[4] = {1.0, 0.0, 5.0, 3.0};
        const double expected_q[4] = {1.0, 0.0, 0.0, 1.0};

        dlaexc_(&wantq, &n, t, &ldt, q, &ldq, &j1, &n1, &n2, work, &info);

        ASSERT_EQ_INT(0, info, "dlaexc_ treats an out-of-range j1 as a no-op");
        ASSERT_TRUE(compare_double_array_ieee(t, expected_t, 4, 0.0),
                    "dlaexc_ leaves T unchanged when j1 is the last block");
        ASSERT_TRUE(compare_double_array_ieee(q, expected_q, 4, 0.0),
                    "dlaexc_ leaves Q unchanged when j1 is the last block");
    }
}

int main(void) {
    srand(42);
    test_dlaexc_basic();
    print_test_summary("dlaexc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
