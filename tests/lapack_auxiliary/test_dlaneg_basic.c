/* Test for dlaneg_ */
#include "../test_common.h"

extern int dlaneg_(const int *n, const double *d, const double *lld, const double *sigma, const double *pivmin,
                   const int *r);

static int dlaneg_reference_count(int n, const double *d, const double *lld, double sigma, double pivmin) {
    if (n <= 0) {
        return 0;
    }

    double pivot = d[0] - sigma;
    int count = 0;

    if (pivot < 0.0) {
        ++count;
    }
    if (fabs(pivot) < pivmin) {
        pivot = (pivot < 0.0) ? -pivmin : pivmin;
    }

    for (int index = 1; index < n; ++index) {
        double diagonal = d[index] + lld[index - 1];
        double offdiag_sq = lld[index - 1] * d[index - 1];

        pivot = (diagonal - sigma) - (offdiag_sq / pivot);
        if (pivot < 0.0) {
            ++count;
        }
        if (fabs(pivot) < pivmin) {
            pivot = (pivot < 0.0) ? -pivmin : pivmin;
        }
    }

    return count;
}

static int dlaneg_diagonal_only_count(int n, const double *d, double sigma) {
    int count = 0;

    for (int index = 0; index < n; ++index) {
        if (d[index] < sigma) {
            ++count;
        }
    }

    return count;
}

static void test_dlaneg_basic(void) {
    TEST_SUITE("dlaneg_ basic");

    TEST_CASE("Returns zero for nonpositive size");
    {
        int n = 0;
        double d[1] = {0.0};
        double lld[1] = {0.0};
        double sigma = 0.0;
        double pivmin = 0.0;
        int twist = 3;
        int result = dlaneg_(&n, d, lld, &sigma, &pivmin, &twist);

        ASSERT_EQ_INT(result, 0, "dlaneg nonpositive n result");
        ASSERT_EQ_INT(twist, 3, "dlaneg leaves twist unchanged");
    }

    TEST_CASE("Matches coupled 2x2 reference count from either twist side");
    {
        int n = 2;
        double d[2] = {1.0, 1.0};
        double lld[1] = {1.0};
        double sigma = 1.5;
        double pivmin = 1.0e-12;
        int left_twist = 1;
        int right_twist = 2;
        int expected = dlaneg_reference_count(n, d, lld, sigma, pivmin);
        int diagonal_only = dlaneg_diagonal_only_count(n, d, sigma);
        int left_result = dlaneg_(&n, d, lld, &sigma, &pivmin, &left_twist);
        int right_result = dlaneg_(&n, d, lld, &sigma, &pivmin, &right_twist);

        ASSERT_EQ_INT(expected, 1, "dlaneg 2x2 reference count");
        ASSERT_TRUE(expected != diagonal_only, "dlaneg uses coupling information");
        ASSERT_EQ_INT(left_result, expected, "dlaneg left twist count");
        ASSERT_EQ_INT(right_result, expected, "dlaneg right twist count");
        ASSERT_EQ_INT(left_twist, 1, "dlaneg preserves left twist input");
        ASSERT_EQ_INT(right_twist, 2, "dlaneg preserves right twist input");
    }

    TEST_CASE("Matches reconstructed tridiagonal Sturm count for middle twist");
    {
        int n = 3;
        double d[3] = {1.0, 2.5, 1.5};
        double lld[2] = {1.0, 0.5};
        double sigma = 1.75;
        double pivmin = 1.0e-12;
        int twist = 2;
        int expected = dlaneg_reference_count(n, d, lld, sigma, pivmin);
        int result = dlaneg_(&n, d, lld, &sigma, &pivmin, &twist);

        ASSERT_EQ_INT(result, expected, "dlaneg middle twist count");
        ASSERT_EQ_INT(twist, 2, "dlaneg preserves middle twist input");
    }
}

int main(void) {
    srand(42);
    test_dlaneg_basic();
    print_test_summary("dlaneg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
