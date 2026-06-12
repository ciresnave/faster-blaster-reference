/* Tests for clatrz_ */
#include "../test_common.h"

extern void clatrz_(int *m, int *n, int *l, float _Complex *a, int *lda, float _Complex *tau, float _Complex *work);

static void test_clatrz_reduces_upper_trapezoid(void) {
    TEST_SUITE("clatrz_ basic");
    TEST_CASE("Reduces a 2x3 complex upper trapezoid with a trailing reflector");
    {
        int m = 2;
        int n = 3;
        int l = 1;
        int lda = 2;
        float _Complex a[6] = {csetf(1.0F, 0.0F), csetf(0.0F, 0.0F), csetf(3.0F, 0.0F),
                               csetf(3.0F, 0.0F), csetf(4.0F, 0.0F), csetf(4.0F, 0.0F)};
        float _Complex tau[2] = {csetf(0.0F, 0.0F), csetf(0.0F, 0.0F)};
        float _Complex work[2] = {csetf(0.0F, 0.0F), csetf(0.0F, 0.0F)};

        clatrz_(&m, &n, &l, a, &lda, tau, work);

        ASSERT_EQ_FLT(cabsf(a[0] - csetf(1.0F, 0.0F)), 0.0F, 1.0e-5F,
                      "clatrz_ keeps the leading diagonal entry when the final reflector already annihilates the tail");
        ASSERT_EQ_FLT(cabsf(a[2] - csetf(-5.0F, 0.0F)), 0.0F, 1.0e-5F, "clatrz_ updates the first-row trapezoid entry");
        ASSERT_EQ_FLT(cabsf(a[3] - csetf(-5.0F, 0.0F)), 0.0F, 1.0e-5F, "clatrz_ stores the second-row diagonal in R");
        ASSERT_EQ_FLT(cabsf(a[4]), 0.0F, 1.0e-5F, "clatrz_ annihilates the first-row trailing entry");
        ASSERT_EQ_FLT(cabsf(a[5] - csetf(0.5F, 0.0F)), 0.0F, 1.0e-5F,
                      "clatrz_ stores the Householder tail in the last column");
        ASSERT_EQ_FLT(cabsf(tau[0]), 0.0F, 0.0F, "clatrz_ leaves tau[0] zero when no reflector is needed");
        ASSERT_EQ_FLT(cabsf(tau[1] - csetf(1.6F, 0.0F)), 0.0F, 1.0e-5F, "clatrz_ stores the generated reflector scale");
    }
}

static void test_clatrz_handles_complex_diagonal_phase(void) {
    TEST_CASE("Conjugates the scalar path for a single complex row");
    {
        int m = 1;
        int n = 2;
        int l = 1;
        int lda = 1;
        float _Complex a[2] = {csetf(3.0F, 4.0F), csetf(0.0F, 0.0F)};
        float _Complex tau[1] = {csetf(0.0F, 0.0F)};
        float _Complex work[1] = {csetf(7.0F, -2.0F)};

        clatrz_(&m, &n, &l, a, &lda, tau, work);

        ASSERT_EQ_FLT(cabsf(a[0] - csetf(-5.0F, 0.0F)), 0.0F, 1.0e-5F,
                      "clatrz_ overwrites the diagonal with the reflected beta");
        ASSERT_EQ_FLT(cabsf(a[1]), 0.0F, 0.0F, "clatrz_ keeps the Householder tail zero when the row tail is zero");
        ASSERT_EQ_FLT(cabsf(tau[0] - csetf(1.6F, -0.8F)), 0.0F, 1.0e-5F, "clatrz_ stores the conjugated complex tau");
    }
}

static void test_clatrz_quick_return_for_square_matrix(void) {
    TEST_CASE("Square input zeroes tau and leaves A unchanged");
    {
        int m = 2;
        int n = 2;
        int l = 0;
        int lda = 2;
        float _Complex a[4] = {csetf(1.0F, 1.0F), csetf(0.0F, 0.0F), csetf(2.0F, -1.0F), csetf(3.0F, 0.0F)};
        float _Complex tau[2] = {csetf(9.0F, 1.0F), csetf(8.0F, -1.0F)};
        float _Complex work[2] = {csetf(7.0F, 0.0F), csetf(6.0F, 0.0F)};

        clatrz_(&m, &n, &l, a, &lda, tau, work);

        ASSERT_EQ_FLT(cabsf(a[0] - csetf(1.0F, 1.0F)), 0.0F, 0.0F,
                      "clatrz_ leaves A unchanged on the square quick return");
        ASSERT_EQ_FLT(cabsf(a[2] - csetf(2.0F, -1.0F)), 0.0F, 0.0F,
                      "clatrz_ keeps the upper entry unchanged on the square quick return");
        ASSERT_EQ_FLT(cabsf(tau[0]), 0.0F, 0.0F, "clatrz_ zeroes tau[0] on the square quick return");
        ASSERT_EQ_FLT(cabsf(tau[1]), 0.0F, 0.0F, "clatrz_ zeroes tau[1] on the square quick return");
    }
}

int main(void) {
    srand(42);
    test_clatrz_reduces_upper_trapezoid();
    test_clatrz_handles_complex_diagonal_phase();
    test_clatrz_quick_return_for_square_matrix();
    print_test_summary("clatrz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
