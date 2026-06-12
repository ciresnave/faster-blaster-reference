#include "../test_common.h"

extern void claexc_(int *wantq, int *n, float _Complex *t, int *ldt, float _Complex *q, int *ldq, int *j1, int *n1,
                    int *n2, float _Complex *work, int *info);

static void test_claexc_basic(void) {
    TEST_SUITE("claexc_ basic");

    TEST_CASE("Swaps adjacent 1x1 complex Schur blocks");
    {
        int wantq = 1;
        int n = 2;
        int ldt = 2;
        int ldq = 2;
        int j1 = 1;
        int n1 = 1;
        int n2 = 1;
        int info = -1;
        float _Complex t[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 5.0F + (0.0F * _Complex_I),
                               3.0F + (0.0F * _Complex_I)};
        float _Complex q[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               1.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};

        claexc_(&wantq, &n, t, &ldt, q, &ldq, &j1, &n1, &n2, work, &info);

        ASSERT_EQ_INT(0, info, "claexc info");
        ASSERT_EQ_FLT((float)__real__ t[0], 3.0F, 1.0e-5F, "first diagonal swapped");
        ASSERT_EQ_FLT((float)__real__ t[3], 1.0F, 1.0e-5F, "second diagonal swapped");
        ASSERT_EQ_FLT((float)__real__ t[1], 0.0F, 1.0e-5F, "subdiagonal real");
        ASSERT_TRUE(cabsf(q[0] - (1.0F + (0.0F * _Complex_I))) > 1.0e-4F, "claexc_ updates Q during a nontrivial swap");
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
        float _Complex t[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               3.0F + (0.0F * _Complex_I)};
        float _Complex q[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               1.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};
        const float _Complex expected_q[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                                              0.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I)};

        claexc_(&wantq, &n, t, &ldt, q, &ldq, &j1, &n1, &n2, work, &info);

        ASSERT_EQ_INT(0, info, "claexc_ succeeds when only a direct swap is needed");
        ASSERT_EQ_FLT((float)__real__ t[0], 3.0F, 1.0e-6F, "claexc_ swaps the first diagonal entry directly");
        ASSERT_EQ_FLT((float)__real__ t[3], 1.0F, 1.0e-6F, "claexc_ swaps the second diagonal entry directly");
        ASSERT_EQ_FLT((float)__real__ t[1], 0.0F, 0.0F, "claexc_ preserves the exact zero subdiagonal real part");
        ASSERT_TRUE(compare_complex_float_array_ieee(q, expected_q, 4, 0.0F),
                    "claexc_ leaves Q unchanged without a rotation");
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
        float _Complex t[4] = {2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               2.0F + (0.0F * _Complex_I)};
        float _Complex q[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               1.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};
        const float _Complex expected_t[4] = {2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                                              0.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I)};
        const float _Complex expected_q[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                                              0.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I)};

        claexc_(&wantq, &n, t, &ldt, q, &ldq, &j1, &n1, &n2, work, &info);

        ASSERT_EQ_INT(0, info, "claexc_ treats identical blocks as a no-op");
        ASSERT_TRUE(compare_complex_float_array_ieee(t, expected_t, 4, 0.0F),
                    "claexc_ leaves T unchanged for identical blocks");
        ASSERT_TRUE(compare_complex_float_array_ieee(q, expected_q, 4, 0.0F),
                    "claexc_ leaves Q unchanged for identical blocks");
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
        float _Complex t[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 5.0F + (0.0F * _Complex_I),
                               3.0F + (0.0F * _Complex_I)};
        float _Complex q[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               1.0F + (0.0F * _Complex_I)};
        float _Complex work[1] = {0.0F + (0.0F * _Complex_I)};
        const float _Complex expected_t[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                                              5.0F + (0.0F * _Complex_I), 3.0F + (0.0F * _Complex_I)};
        const float _Complex expected_q[4] = {1.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                                              0.0F + (0.0F * _Complex_I), 1.0F + (0.0F * _Complex_I)};

        claexc_(&wantq, &n, t, &ldt, q, &ldq, &j1, &n1, &n2, work, &info);

        ASSERT_EQ_INT(0, info, "claexc_ treats an out-of-range j1 as a no-op");
        ASSERT_TRUE(compare_complex_float_array_ieee(t, expected_t, 4, 0.0F),
                    "claexc_ leaves T unchanged when j1 is the last block");
        ASSERT_TRUE(compare_complex_float_array_ieee(q, expected_q, 4, 0.0F),
                    "claexc_ leaves Q unchanged when j1 is the last block");
    }
}

int main(void) {
    srand(42);
    test_claexc_basic();
    print_test_summary("claexc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
