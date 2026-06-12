/* Test for zlasr_ - apply sequence of plane rotations to a complex matrix. */
#include "../test_common.h"
#include <stdlib.h>

extern void zlasr_(char *side, char *pivot, char *direct, int *m, int *n, double *c, double *s, double _Complex *a,
                   int *lda);

static const double k_tol = 1.0e-12;

static void assert_complex_eq(double _Complex actual, double expected_real, double expected_imag, const char *label) {
    ASSERT_EQ_DBL(__real__ actual, expected_real, k_tol, label);
    ASSERT_EQ_DBL(__imag__ actual, expected_imag, k_tol, label);
}

static void test_quick_return_zero_rows(void) {
    TEST_SUITE("zlasr_ quick return");
    TEST_CASE("m=0 leaves matrix unchanged");
    {
        char side = 'L';
        char pivot = 'V';
        char direct = 'F';
        int m = 0;
        int n = 2;
        int lda = 1;
        double c[1] = {0.0};
        double s[1] = {1.0};
        double _Complex a[2] = {cset(7.0, 8.0), cset(9.0, 10.0)};

        zlasr_(&side, &pivot, &direct, &m, &n, c, s, a, &lda);

        assert_complex_eq(a[0], 7.0, 8.0, "a[0] unchanged");
        assert_complex_eq(a[1], 9.0, 10.0, "a[1] unchanged");
    }
}

static void test_left_variable_forward(void) {
    TEST_SUITE("zlasr_ left variable forward");
    TEST_CASE("left rotations update row pairs");
    {
        char side = 'L';
        char pivot = 'V';
        char direct = 'F';
        int m = 2;
        int n = 2;
        int lda = 2;
        double c[1] = {0.0};
        double s[1] = {1.0};
        double _Complex a[4] = {cset(1.0, 2.0), cset(3.0, 4.0), cset(5.0, 6.0), cset(7.0, 8.0)};

        zlasr_(&side, &pivot, &direct, &m, &n, c, s, a, &lda);

        assert_complex_eq(a[0], 3.0, 4.0, "A(1,1)");
        assert_complex_eq(a[1], -1.0, -2.0, "A(2,1)");
        assert_complex_eq(a[2], 7.0, 8.0, "A(1,2)");
        assert_complex_eq(a[3], -5.0, -6.0, "A(2,2)");
    }
}

static void test_right_variable_forward(void) {
    TEST_SUITE("zlasr_ right variable forward");
    TEST_CASE("right rotations update column pairs");
    {
        char side = 'R';
        char pivot = 'V';
        char direct = 'F';
        int m = 2;
        int n = 2;
        int lda = 2;
        double c[1] = {0.0};
        double s[1] = {1.0};
        double _Complex a[4] = {cset(1.0, 2.0), cset(3.0, 4.0), cset(5.0, 6.0), cset(7.0, 8.0)};

        zlasr_(&side, &pivot, &direct, &m, &n, c, s, a, &lda);

        assert_complex_eq(a[0], 5.0, 6.0, "A(1,1)");
        assert_complex_eq(a[1], 7.0, 8.0, "A(2,1)");
        assert_complex_eq(a[2], -1.0, -2.0, "A(1,2)");
        assert_complex_eq(a[3], -3.0, -4.0, "A(2,2)");
    }
}

static void test_left_variable_backward(void) {
    TEST_SUITE("zlasr_ left variable backward");
    TEST_CASE("backward order applies every rotation");
    {
        char side = 'L';
        char pivot = 'V';
        char direct = 'B';
        int m = 3;
        int n = 1;
        int lda = 3;
        double c[2] = {0.0, 0.0};
        double s[2] = {1.0, 1.0};
        double _Complex a[3] = {cset(1.0, 1.0), cset(2.0, 2.0), cset(3.0, 3.0)};

        zlasr_(&side, &pivot, &direct, &m, &n, c, s, a, &lda);

        assert_complex_eq(a[0], 3.0, 3.0, "A(1,1)");
        assert_complex_eq(a[1], -1.0, -1.0, "A(2,1)");
        assert_complex_eq(a[2], -2.0, -2.0, "A(3,1)");
    }
}

static void test_left_top_forward(void) {
    TEST_SUITE("zlasr_ left top forward");
    TEST_CASE("top pivot rotates first row with each following row");
    {
        char side = 'L';
        char pivot = 'T';
        char direct = 'F';
        int m = 3;
        int n = 1;
        int lda = 3;
        double c[2] = {0.0, 0.0};
        double s[2] = {1.0, 1.0};
        double _Complex a[3] = {cset(1.0, 1.0), cset(2.0, 2.0), cset(3.0, 3.0)};

        zlasr_(&side, &pivot, &direct, &m, &n, c, s, a, &lda);

        assert_complex_eq(a[0], 3.0, 3.0, "A(1,1)");
        assert_complex_eq(a[1], -1.0, -1.0, "A(2,1)");
        assert_complex_eq(a[2], -2.0, -2.0, "A(3,1)");
    }
}

static void test_right_bottom_forward(void) {
    TEST_SUITE("zlasr_ right bottom forward");
    TEST_CASE("bottom pivot rotates each column with the last column");
    {
        char side = 'R';
        char pivot = 'B';
        char direct = 'F';
        int m = 1;
        int n = 3;
        int lda = 1;
        double c[2] = {0.0, 0.0};
        double s[2] = {1.0, 1.0};
        double _Complex a[3] = {cset(1.0, 1.0), cset(2.0, 2.0), cset(3.0, 3.0)};

        zlasr_(&side, &pivot, &direct, &m, &n, c, s, a, &lda);

        assert_complex_eq(a[0], 3.0, 3.0, "A(1,1)");
        assert_complex_eq(a[1], -1.0, -1.0, "A(1,2)");
        assert_complex_eq(a[2], -2.0, -2.0, "A(1,3)");
    }
}

int main(void) {
    srand(42);
    test_quick_return_zero_rows();
    test_left_variable_forward();
    test_right_variable_forward();
    test_left_variable_backward();
    test_left_top_forward();
    test_right_bottom_forward();
    print_test_summary("zlasr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
