#include "../test_common.h"

extern void zlaexc_(int *wantq, int *n, double _Complex *t, int *ldt, double _Complex *q, int *ldq, int *j1, int *n1,
                    int *n2, double _Complex *work, int *info);

static void test_zlaexc_basic(void) {
    TEST_SUITE("zlaexc_ basic");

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
        double _Complex t[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 5.0 + (0.0 * _Complex_I),
                                3.0 + (0.0 * _Complex_I)};
        double _Complex q[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                1.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zlaexc_(&wantq, &n, t, &ldt, q, &ldq, &j1, &n1, &n2, work, &info);

        ASSERT_EQ_INT(0, info, "zlaexc info");
        ASSERT_EQ_DBL((double)__real__ t[0], 3.0, 1.0e-12, "first diagonal swapped");
        ASSERT_EQ_DBL((double)__real__ t[3], 1.0, 1.0e-12, "second diagonal swapped");
        ASSERT_EQ_DBL((double)__real__ t[1], 0.0, 1.0e-12, "subdiagonal real");
        ASSERT_TRUE(cabs(q[0] - (1.0 + (0.0 * _Complex_I))) > 1.0e-12, "zlaexc_ updates Q during a nontrivial swap");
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
        double _Complex t[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                3.0 + (0.0 * _Complex_I)};
        double _Complex q[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                1.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};
        const double _Complex expected_q[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                               0.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I)};

        zlaexc_(&wantq, &n, t, &ldt, q, &ldq, &j1, &n1, &n2, work, &info);

        ASSERT_EQ_INT(0, info, "zlaexc_ succeeds when only a direct swap is needed");
        ASSERT_EQ_DBL((double)__real__ t[0], 3.0, 1.0e-12, "zlaexc_ swaps the first diagonal entry directly");
        ASSERT_EQ_DBL((double)__real__ t[3], 1.0, 1.0e-12, "zlaexc_ swaps the second diagonal entry directly");
        ASSERT_EQ_DBL((double)__real__ t[1], 0.0, 0.0, "zlaexc_ preserves the exact zero subdiagonal real part");
        ASSERT_TRUE(compare_complex_double_array_ieee(q, expected_q, 4, 0.0),
                    "zlaexc_ leaves Q unchanged without a rotation");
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
        double _Complex t[4] = {2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                2.0 + (0.0 * _Complex_I)};
        double _Complex q[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                1.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};
        const double _Complex expected_t[4] = {2.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                               0.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I)};
        const double _Complex expected_q[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                               0.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I)};

        zlaexc_(&wantq, &n, t, &ldt, q, &ldq, &j1, &n1, &n2, work, &info);

        ASSERT_EQ_INT(0, info, "zlaexc_ treats identical blocks as a no-op");
        ASSERT_TRUE(compare_complex_double_array_ieee(t, expected_t, 4, 0.0),
                    "zlaexc_ leaves T unchanged for identical blocks");
        ASSERT_TRUE(compare_complex_double_array_ieee(q, expected_q, 4, 0.0),
                    "zlaexc_ leaves Q unchanged for identical blocks");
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
        double _Complex t[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 5.0 + (0.0 * _Complex_I),
                                3.0 + (0.0 * _Complex_I)};
        double _Complex q[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                1.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};
        const double _Complex expected_t[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                               5.0 + (0.0 * _Complex_I), 3.0 + (0.0 * _Complex_I)};
        const double _Complex expected_q[4] = {1.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                               0.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I)};

        zlaexc_(&wantq, &n, t, &ldt, q, &ldq, &j1, &n1, &n2, work, &info);

        ASSERT_EQ_INT(0, info, "zlaexc_ treats an out-of-range j1 as a no-op");
        ASSERT_TRUE(compare_complex_double_array_ieee(t, expected_t, 4, 0.0),
                    "zlaexc_ leaves T unchanged when j1 is the last block");
        ASSERT_TRUE(compare_complex_double_array_ieee(q, expected_q, 4, 0.0),
                    "zlaexc_ leaves Q unchanged when j1 is the last block");
    }
}

int main(void) {
    srand(42);
    test_zlaexc_basic();
    print_test_summary("zlaexc_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
