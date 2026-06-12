/* Tests for zlatrz_ */
#include "../test_common.h"

extern void zlatrz_(int *m, int *n, int *l, double _Complex *a, int *lda, double _Complex *tau, double _Complex *work);

static void test_zlatrz_reduces_upper_trapezoid(void) {
    TEST_SUITE("zlatrz_ basic");
    TEST_CASE("Reduces a 2x3 complex upper trapezoid with a trailing reflector");
    {
        int m = 2;
        int n = 3;
        int l = 1;
        int lda = 2;
        double _Complex a[6] = {cset(1.0, 0.0), cset(0.0, 0.0), cset(3.0, 0.0),
                                cset(3.0, 0.0), cset(4.0, 0.0), cset(4.0, 0.0)};
        double _Complex tau[2] = {cset(0.0, 0.0), cset(0.0, 0.0)};
        double _Complex work[2] = {cset(0.0, 0.0), cset(0.0, 0.0)};

        zlatrz_(&m, &n, &l, a, &lda, tau, work);

        ASSERT_EQ_DBL(cabs(a[0] - cset(1.0, 0.0)), 0.0, 1.0e-12,
                      "zlatrz_ keeps the leading diagonal entry when the final reflector already annihilates the tail");
        ASSERT_EQ_DBL(cabs(a[2] - cset(-5.0, 0.0)), 0.0, 1.0e-12, "zlatrz_ updates the first-row trapezoid entry");
        ASSERT_EQ_DBL(cabs(a[3] - cset(-5.0, 0.0)), 0.0, 1.0e-12, "zlatrz_ stores the second-row diagonal in R");
        ASSERT_EQ_DBL(cabs(a[4]), 0.0, 1.0e-12, "zlatrz_ annihilates the first-row trailing entry");
        ASSERT_EQ_DBL(cabs(a[5] - cset(0.5, 0.0)), 0.0, 1.0e-12,
                      "zlatrz_ stores the Householder tail in the last column");
        ASSERT_EQ_DBL(cabs(tau[0]), 0.0, 0.0, "zlatrz_ leaves tau[0] zero when no reflector is needed");
        ASSERT_EQ_DBL(cabs(tau[1] - cset(1.6, 0.0)), 0.0, 1.0e-12, "zlatrz_ stores the generated reflector scale");
    }
}

static void test_zlatrz_handles_complex_diagonal_phase(void) {
    TEST_CASE("Conjugates the scalar path for a single complex row");
    {
        int m = 1;
        int n = 2;
        int l = 1;
        int lda = 1;
        double _Complex a[2] = {cset(3.0, 4.0), cset(0.0, 0.0)};
        double _Complex tau[1] = {cset(0.0, 0.0)};
        double _Complex work[1] = {cset(7.0, -2.0)};

        zlatrz_(&m, &n, &l, a, &lda, tau, work);

        ASSERT_EQ_DBL(cabs(a[0] - cset(-5.0, 0.0)), 0.0, 1.0e-12,
                      "zlatrz_ overwrites the diagonal with the reflected beta");
        ASSERT_EQ_DBL(cabs(a[1]), 0.0, 0.0, "zlatrz_ keeps the Householder tail zero when the row tail is zero");
        ASSERT_EQ_DBL(cabs(tau[0] - cset(1.6, -0.8)), 0.0, 1.0e-12, "zlatrz_ stores the conjugated complex tau");
    }
}

static void test_zlatrz_quick_return_for_square_matrix(void) {
    TEST_CASE("Square input zeroes tau and leaves A unchanged");
    {
        int m = 2;
        int n = 2;
        int l = 0;
        int lda = 2;
        double _Complex a[4] = {cset(1.0, 1.0), cset(0.0, 0.0), cset(2.0, -1.0), cset(3.0, 0.0)};
        double _Complex tau[2] = {cset(9.0, 1.0), cset(8.0, -1.0)};
        double _Complex work[2] = {cset(7.0, 0.0), cset(6.0, 0.0)};

        zlatrz_(&m, &n, &l, a, &lda, tau, work);

        ASSERT_EQ_DBL(cabs(a[0] - cset(1.0, 1.0)), 0.0, 0.0, "zlatrz_ leaves A unchanged on the square quick return");
        ASSERT_EQ_DBL(cabs(a[2] - cset(2.0, -1.0)), 0.0, 0.0,
                      "zlatrz_ keeps the upper entry unchanged on the square quick return");
        ASSERT_EQ_DBL(cabs(tau[0]), 0.0, 0.0, "zlatrz_ zeroes tau[0] on the square quick return");
        ASSERT_EQ_DBL(cabs(tau[1]), 0.0, 0.0, "zlatrz_ zeroes tau[1] on the square quick return");
    }
}

int main(void) {
    srand(42);
    test_zlatrz_reduces_upper_trapezoid();
    test_zlatrz_handles_complex_diagonal_phase();
    test_zlatrz_quick_return_for_square_matrix();
    print_test_summary("zlatrz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
