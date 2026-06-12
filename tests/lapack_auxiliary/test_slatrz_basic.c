/* Tests for slatrz_ */
#include "../test_common.h"

extern void slatrz_(int *m, int *n, int *l, float *a, int *lda, float *tau, float *work);

static void test_slatrz_reduces_upper_trapezoid(void) {
    TEST_SUITE("slatrz_ basic");
    TEST_CASE("Reduces a 2x3 upper trapezoid with a trailing reflector");
    {
        int m = 2;
        int n = 3;
        int l = 1;
        int lda = 2;
        float a[6] = {1.0F, 0.0F, 3.0F, 3.0F, 4.0F, 4.0F};
        float tau[2] = {0.0F, 0.0F};
        float work[2] = {0.0F, 0.0F};

        slatrz_(&m, &n, &l, a, &lda, tau, work);

        ASSERT_EQ_FLT(a[0], 1.0F, 1.0e-6F,
                      "slatrz_ keeps the leading diagonal entry when the final reflector already annihilates the tail");
        ASSERT_EQ_FLT(a[2], -5.0F, 1.0e-6F, "slatrz_ updates the first-row trapezoid entry");
        ASSERT_EQ_FLT(a[3], -5.0F, 1.0e-6F, "slatrz_ stores the second-row diagonal in R");
        ASSERT_EQ_FLT(a[4], 0.0F, 1.0e-6F, "slatrz_ annihilates the first-row trailing entry");
        ASSERT_EQ_FLT(a[5], 0.5F, 1.0e-6F, "slatrz_ stores the Householder tail in the last column");
        ASSERT_EQ_FLT(tau[0], 0.0F, 0.0F, "slatrz_ leaves tau[0] zero when no reflector is needed");
        ASSERT_EQ_FLT(tau[1], 1.6F, 1.0e-6F, "slatrz_ stores the generated reflector scale");
    }
}

static void test_slatrz_generates_single_row_reflector(void) {
    TEST_CASE("Generates a reflector for a single upper-trapezoid row");
    {
        int m = 1;
        int n = 2;
        int l = 1;
        int lda = 1;
        float a[2] = {3.0F, 4.0F};
        float tau[1] = {0.0F};
        float work[1] = {7.0F};

        slatrz_(&m, &n, &l, a, &lda, tau, work);

        ASSERT_EQ_FLT(a[0], -5.0F, 1.0e-6F, "slatrz_ overwrites the diagonal with beta for a single row");
        ASSERT_EQ_FLT(a[1], 0.5F, 1.0e-6F, "slatrz_ stores the single-row Householder tail");
        ASSERT_EQ_FLT(tau[0], 1.6F, 1.0e-6F, "slatrz_ computes tau for a single row");
    }
}

static void test_slatrz_quick_return_for_square_matrix(void) {
    TEST_CASE("Square input zeroes tau and leaves A unchanged");
    {
        int m = 2;
        int n = 2;
        int l = 0;
        int lda = 2;
        float a[4] = {1.0F, 0.0F, 2.0F, 3.0F};
        float tau[2] = {9.0F, 8.0F};
        float work[2] = {7.0F, 6.0F};

        slatrz_(&m, &n, &l, a, &lda, tau, work);

        ASSERT_EQ_FLT(a[0], 1.0F, 0.0F, "slatrz_ leaves A unchanged on the square quick return");
        ASSERT_EQ_FLT(a[2], 2.0F, 0.0F, "slatrz_ keeps the upper entry unchanged on the square quick return");
        ASSERT_EQ_FLT(tau[0], 0.0F, 0.0F, "slatrz_ zeroes tau[0] on the square quick return");
        ASSERT_EQ_FLT(tau[1], 0.0F, 0.0F, "slatrz_ zeroes tau[1] on the square quick return");
    }
}

int main(void) {
    srand(42);
    test_slatrz_reduces_upper_trapezoid();
    test_slatrz_generates_single_row_reflector();
    test_slatrz_quick_return_for_square_matrix();
    print_test_summary("slatrz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
