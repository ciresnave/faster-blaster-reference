/* Test for slaneg_ */
#include "../test_common.h"

extern int slaneg_(const int *n, const float *d, const float *lld, const float *sigma, const float *pivmin,
                   const int *r);

static int slaneg_reference_count(int n, const float *d, const float *lld, float sigma, float pivmin) {
    if (n <= 0) {
        return 0;
    }

    float pivot = d[0] - sigma;
    int count = 0;

    if (pivot < 0.0F) {
        ++count;
    }
    if (fabsf(pivot) < pivmin) {
        pivot = (pivot < 0.0F) ? -pivmin : pivmin;
    }

    for (int index = 1; index < n; ++index) {
        float diagonal = d[index] + lld[index - 1];
        float offdiag_sq = lld[index - 1] * d[index - 1];

        pivot = (diagonal - sigma) - (offdiag_sq / pivot);
        if (pivot < 0.0F) {
            ++count;
        }
        if (fabsf(pivot) < pivmin) {
            pivot = (pivot < 0.0F) ? -pivmin : pivmin;
        }
    }

    return count;
}

static int slaneg_diagonal_only_count(int n, const float *d, float sigma) {
    int count = 0;

    for (int index = 0; index < n; ++index) {
        if (d[index] < sigma) {
            ++count;
        }
    }

    return count;
}

static void test_slaneg_basic(void) {
    TEST_SUITE("slaneg_ basic");

    TEST_CASE("Returns zero for nonpositive size");
    {
        int n = 0;
        float d[1] = {0.0F};
        float lld[1] = {0.0F};
        float sigma = 0.0F;
        float pivmin = 0.0F;
        int twist = 3;
        int result = slaneg_(&n, d, lld, &sigma, &pivmin, &twist);

        ASSERT_EQ_INT(result, 0, "slaneg nonpositive n result");
        ASSERT_EQ_INT(twist, 3, "slaneg leaves twist unchanged");
    }

    TEST_CASE("Matches coupled 2x2 reference count from either twist side");
    {
        int n = 2;
        float d[2] = {1.0F, 1.0F};
        float lld[1] = {1.0F};
        float sigma = 1.5F;
        float pivmin = 1.0e-5F;
        int left_twist = 1;
        int right_twist = 2;
        int expected = slaneg_reference_count(n, d, lld, sigma, pivmin);
        int diagonal_only = slaneg_diagonal_only_count(n, d, sigma);
        int left_result = slaneg_(&n, d, lld, &sigma, &pivmin, &left_twist);
        int right_result = slaneg_(&n, d, lld, &sigma, &pivmin, &right_twist);

        ASSERT_EQ_INT(expected, 1, "slaneg 2x2 reference count");
        ASSERT_TRUE(expected != diagonal_only, "slaneg uses coupling information");
        ASSERT_EQ_INT(left_result, expected, "slaneg left twist count");
        ASSERT_EQ_INT(right_result, expected, "slaneg right twist count");
        ASSERT_EQ_INT(left_twist, 1, "slaneg preserves left twist input");
        ASSERT_EQ_INT(right_twist, 2, "slaneg preserves right twist input");
    }

    TEST_CASE("Matches reconstructed tridiagonal Sturm count for middle twist");
    {
        int n = 3;
        float d[3] = {1.0F, 2.5F, 1.5F};
        float lld[2] = {1.0F, 0.5F};
        float sigma = 1.75F;
        float pivmin = 1.0e-5F;
        int twist = 2;
        int expected = slaneg_reference_count(n, d, lld, sigma, pivmin);
        int result = slaneg_(&n, d, lld, &sigma, &pivmin, &twist);

        ASSERT_EQ_INT(result, expected, "slaneg middle twist count");
        ASSERT_EQ_INT(twist, 2, "slaneg preserves middle twist input");
    }
}

int main(void) {
    srand(42);
    test_slaneg_basic();
    print_test_summary("slaneg_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
