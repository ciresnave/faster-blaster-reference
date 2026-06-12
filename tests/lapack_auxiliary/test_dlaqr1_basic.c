/* Test for dlaqr1_ */
#include "../test_common.h"

extern void dlaqr1_(int *n, double *h, int *ldh, double *sr1, double *si1, double *sr2, double *si2, double *v);

static void test_dlaqr1_basic(void) {
    TEST_SUITE("dlaqr1_ basic");

    TEST_CASE("2x2 double-shift start vector matches the LAPACK formula");
    {
        int n = 2;
        int ldh = 2;
        double h[4] = {4.0, 1.0, 2.0, 3.0};
        double sr1 = 1.0;
        double si1 = 0.0;
        double sr2 = 2.0;
        double si2 = 0.0;
        double v[3] = {0.0, 0.0, 0.0};

        dlaqr1_(&n, h, &ldh, &sr1, &si1, &sr2, &si2, v);

        ASSERT_EQ_DBL(v[0], 8.0 / 3.0, 1.0e-12, "dlaqr1 2x2 v0");
        ASSERT_EQ_DBL(v[1], 4.0 / 3.0, 1.0e-12, "dlaqr1 2x2 v1");
        ASSERT_EQ_DBL(v[2], 0.0, 1.0e-12, "dlaqr1 2x2 v2");
    }

    TEST_CASE("3x3 double-shift start vector matches the LAPACK formula");
    {
        int n = 3;
        int ldh = 3;
        double h[9] = {4.0, 1.0, 0.0, 5.0, 3.0, 2.0, 6.0, 7.0, 8.0};
        double sr1 = 1.0;
        double si1 = 0.0;
        double sr2 = 2.0;
        double si2 = 0.0;
        double v[3] = {0.0, 0.0, 0.0};

        dlaqr1_(&n, h, &ldh, &sr1, &si1, &sr2, &si2, v);

        ASSERT_EQ_DBL(v[0], 11.0 / 3.0, 1.0e-12, "dlaqr1 3x3 v0");
        ASSERT_EQ_DBL(v[1], 4.0 / 3.0, 1.0e-12, "dlaqr1 3x3 v1");
        ASSERT_EQ_DBL(v[2], 7.0 / 3.0, 1.0e-12, "dlaqr1 3x3 v2");
    }

    TEST_CASE("3x3 start vector handles nonzero imaginary shifts and the h31 path");
    {
        int n = 3;
        int ldh = 3;
        double h[9] = {3.0, 2.0, -1.0, 5.0, -4.0, 6.0, 7.0, -8.0, 9.0};
        double sr1 = 1.0;
        double si1 = 2.0;
        double sr2 = -2.0;
        double si2 = -3.0;
        double v[3] = {0.0, 0.0, 0.0};

        dlaqr1_(&n, h, &ldh, &sr1, &si1, &sr2, &si2, v);

        ASSERT_EQ_DBL(v[0], 19.0 / 11.0, 1.0e-12, "dlaqr1 complex shifts v0");
        ASSERT_EQ_DBL(v[1], -6.0 / 11.0, 1.0e-12, "dlaqr1 complex shifts v1");
        ASSERT_EQ_DBL(v[2], -29.0 / 11.0, 1.0e-12, "dlaqr1 complex shifts v2");
    }

    TEST_CASE("Exact zero scale returns the zero vector");
    {
        int n = 3;
        int ldh = 3;
        double h[9] = {2.0, 0.0, 0.0, 5.0, 4.0, 6.0, 7.0, 8.0, 9.0};
        double sr1 = -1.0;
        double si1 = 4.0;
        double sr2 = 2.0;
        double si2 = 0.0;
        double v[3] = {13.0, -14.0, 15.0};

        dlaqr1_(&n, h, &ldh, &sr1, &si1, &sr2, &si2, v);

        ASSERT_EQ_DBL(v[0], 0.0, 1.0e-12, "dlaqr1 zero scale v0");
        ASSERT_EQ_DBL(v[1], 0.0, 1.0e-12, "dlaqr1 zero scale v1");
        ASSERT_EQ_DBL(v[2], 0.0, 1.0e-12, "dlaqr1 zero scale v2");
    }
}

int main(void) {
    srand(42);
    test_dlaqr1_basic();
    print_test_summary("dlaqr1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
