/* Tests for dlatrz_ */
#include "../test_common.h"

extern void dlatrz_(int *m, int *n, int *l, double *a, int *lda, double *tau, double *work);

static void test_dlatrz_reduces_upper_trapezoid(void) {
    TEST_SUITE("dlatrz_ basic");
    TEST_CASE("Reduces a 2x3 upper trapezoid with a trailing reflector");
    {
        int m = 2;
        int n = 3;
        int l = 1;
        int lda = 2;
        double a[6] = {1.0, 0.0, 3.0, 3.0, 4.0, 4.0};
        double tau[2] = {0.0, 0.0};
        double work[2] = {0.0, 0.0};

        dlatrz_(&m, &n, &l, a, &lda, tau, work);

        ASSERT_EQ_DBL(a[0], 1.0, 1.0e-12,
                      "dlatrz_ keeps the leading diagonal entry when the final reflector already annihilates the tail");
        ASSERT_EQ_DBL(a[2], -5.0, 1.0e-12, "dlatrz_ updates the first-row trapezoid entry");
        ASSERT_EQ_DBL(a[3], -5.0, 1.0e-12, "dlatrz_ stores the second-row diagonal in R");
        ASSERT_EQ_DBL(a[4], 0.0, 1.0e-12, "dlatrz_ annihilates the first-row trailing entry");
        ASSERT_EQ_DBL(a[5], 0.5, 1.0e-12, "dlatrz_ stores the Householder tail in the last column");
        ASSERT_EQ_DBL(tau[0], 0.0, 0.0, "dlatrz_ leaves tau[0] zero when no reflector is needed");
        ASSERT_EQ_DBL(tau[1], 1.6, 1.0e-12, "dlatrz_ stores the generated reflector scale");
    }
}

static void test_dlatrz_generates_single_row_reflector(void) {
    TEST_CASE("Generates a reflector for a single upper-trapezoid row");
    {
        int m = 1;
        int n = 2;
        int l = 1;
        int lda = 1;
        double a[2] = {3.0, 4.0};
        double tau[1] = {0.0};
        double work[1] = {7.0};

        dlatrz_(&m, &n, &l, a, &lda, tau, work);

        ASSERT_EQ_DBL(a[0], -5.0, 1.0e-12, "dlatrz_ overwrites the diagonal with beta for a single row");
        ASSERT_EQ_DBL(a[1], 0.5, 1.0e-12, "dlatrz_ stores the single-row Householder tail");
        ASSERT_EQ_DBL(tau[0], 1.6, 1.0e-12, "dlatrz_ computes tau for a single row");
    }
}

static void test_dlatrz_quick_return_for_square_matrix(void) {
    TEST_CASE("Square input zeroes tau and leaves A unchanged");
    {
        int m = 2;
        int n = 2;
        int l = 0;
        int lda = 2;
        double a[4] = {1.0, 0.0, 2.0, 3.0};
        double tau[2] = {9.0, 8.0};
        double work[2] = {7.0, 6.0};

        dlatrz_(&m, &n, &l, a, &lda, tau, work);

        ASSERT_EQ_DBL(a[0], 1.0, 0.0, "dlatrz_ leaves A unchanged on the square quick return");
        ASSERT_EQ_DBL(a[2], 2.0, 0.0, "dlatrz_ keeps the upper entry unchanged on the square quick return");
        ASSERT_EQ_DBL(tau[0], 0.0, 0.0, "dlatrz_ zeroes tau[0] on the square quick return");
        ASSERT_EQ_DBL(tau[1], 0.0, 0.0, "dlatrz_ zeroes tau[1] on the square quick return");
    }
}

int main(void) {
    srand(42);
    test_dlatrz_reduces_upper_trapezoid();
    test_dlatrz_generates_single_row_reflector();
    test_dlatrz_quick_return_for_square_matrix();
    print_test_summary("dlatrz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
