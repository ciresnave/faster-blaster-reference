#include "../test_common.h"

extern void slaexc_(int *wantq, int *n, float *t, int *ldt, float *q, int *ldq, int *j1, int *n1, int *n2, float *work,
                    int *info);

static void test_slaexc_basic(void) {
    TEST_SUITE("slaexc_ basic");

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
        float t[4] = {1.0F, 0.0F, 5.0F, 3.0F};
        float q[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        float work[1] = {0.0F};

        slaexc_(&wantq, &n, t, &ldt, q, &ldq, &j1, &n1, &n2, work, &info);

        ASSERT_EQ_INT(0, info, "slaexc info");
        ASSERT_EQ_FLT(t[0], 3.0F, 1.0e-5F, "first diagonal swapped");
        ASSERT_EQ_FLT(t[3], 1.0F, 1.0e-5F, "second diagonal swapped");
        ASSERT_EQ_FLT(t[1], 0.0F, 1.0e-5F, "subdiagonal cleared");
        ASSERT_TRUE(fabsf(q[0] - 1.0F) > 1.0e-4F, "slaexc_ updates Q during a nontrivial swap");
        ASSERT_EQ_FLT((q[0] * q[0]) + (q[1] * q[1]), 1.0F, 1.0e-4F, "slaexc_ keeps Q column 0 normalized");
        ASSERT_EQ_FLT((q[2] * q[2]) + (q[3] * q[3]), 1.0F, 1.0e-4F, "slaexc_ keeps Q column 1 normalized");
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
        float t[4] = {1.0F, 0.0F, 0.0F, 3.0F};
        float q[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        float work[1] = {123.0F};
        const float expected_q[4] = {1.0F, 0.0F, 0.0F, 1.0F};

        slaexc_(&wantq, &n, t, &ldt, q, &ldq, &j1, &n1, &n2, work, &info);

        ASSERT_EQ_INT(0, info, "slaexc_ succeeds when only a direct swap is needed");
        ASSERT_EQ_FLT(t[0], 3.0F, 1.0e-6F, "slaexc_ swaps the first diagonal entry directly");
        ASSERT_EQ_FLT(t[3], 1.0F, 1.0e-6F, "slaexc_ swaps the second diagonal entry directly");
        ASSERT_EQ_FLT(t[1], 0.0F, 0.0F, "slaexc_ preserves the exact zero subdiagonal");
        ASSERT_TRUE(compare_float_array_ieee(q, expected_q, 4, 0.0F), "slaexc_ leaves Q unchanged without a rotation");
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
        float t[4] = {2.0F, 0.0F, 0.0F, 2.0F};
        float q[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        float work[1] = {0.0F};
        const float expected_t[4] = {2.0F, 0.0F, 0.0F, 2.0F};
        const float expected_q[4] = {1.0F, 0.0F, 0.0F, 1.0F};

        slaexc_(&wantq, &n, t, &ldt, q, &ldq, &j1, &n1, &n2, work, &info);

        ASSERT_EQ_INT(0, info, "slaexc_ treats identical blocks as a no-op");
        ASSERT_TRUE(compare_float_array_ieee(t, expected_t, 4, 0.0F),
                    "slaexc_ leaves T unchanged for identical blocks");
        ASSERT_TRUE(compare_float_array_ieee(q, expected_q, 4, 0.0F),
                    "slaexc_ leaves Q unchanged for identical blocks");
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
        float t[4] = {1.0F, 0.0F, 5.0F, 3.0F};
        float q[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        float work[1] = {0.0F};
        const float expected_t[4] = {1.0F, 0.0F, 5.0F, 3.0F};
        const float expected_q[4] = {1.0F, 0.0F, 0.0F, 1.0F};

        slaexc_(&wantq, &n, t, &ldt, q, &ldq, &j1, &n1, &n2, work, &info);

        ASSERT_EQ_INT(0, info, "slaexc_ treats an out-of-range j1 as a no-op");
        ASSERT_TRUE(compare_float_array_ieee(t, expected_t, 4, 0.0F),
                    "slaexc_ leaves T unchanged when j1 is the last block");
        ASSERT_TRUE(compare_float_array_ieee(q, expected_q, 4, 0.0F),
                    "slaexc_ leaves Q unchanged when j1 is the last block");
    }
}

int main(void) {
    srand(42);
    test_slaexc_basic();
    print_test_summary("slaexc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
