/* Test for clasr_ - apply sequence of plane rotations to a complex matrix. */
#include "../test_common.h"
#include <stdlib.h>

extern void clasr_(char *side, char *pivot, char *direct, int *m, int *n, float *c, float *s, float _Complex *a,
                   int *lda);

static const float k_tol = 1.0e-6F;

static void assert_complex_eq(float _Complex actual, float expected_real, float expected_imag, const char *label) {
    ASSERT_EQ_FLT(__real__ actual, expected_real, k_tol, label);
    ASSERT_EQ_FLT(__imag__ actual, expected_imag, k_tol, label);
}

static void test_quick_return_zero_rows(void) {
    TEST_SUITE("clasr_ quick return");
    TEST_CASE("m=0 leaves matrix unchanged");
    {
        char side = 'L';
        char pivot = 'V';
        char direct = 'F';
        int m = 0;
        int n = 2;
        int lda = 1;
        float c[1] = {0.0F};
        float s[1] = {1.0F};
        float _Complex a[2] = {csetf(7.0F, 8.0F), csetf(9.0F, 10.0F)};

        clasr_(&side, &pivot, &direct, &m, &n, c, s, a, &lda);

        assert_complex_eq(a[0], 7.0F, 8.0F, "a[0] unchanged");
        assert_complex_eq(a[1], 9.0F, 10.0F, "a[1] unchanged");
    }
}

static void test_left_variable_forward(void) {
    TEST_SUITE("clasr_ left variable forward");
    TEST_CASE("left rotations update row pairs");
    {
        char side = 'L';
        char pivot = 'V';
        char direct = 'F';
        int m = 2;
        int n = 2;
        int lda = 2;
        float c[1] = {0.0F};
        float s[1] = {1.0F};
        float _Complex a[4] = {csetf(1.0F, 2.0F), csetf(3.0F, 4.0F), csetf(5.0F, 6.0F), csetf(7.0F, 8.0F)};

        clasr_(&side, &pivot, &direct, &m, &n, c, s, a, &lda);

        assert_complex_eq(a[0], 3.0F, 4.0F, "A(1,1)");
        assert_complex_eq(a[1], -1.0F, -2.0F, "A(2,1)");
        assert_complex_eq(a[2], 7.0F, 8.0F, "A(1,2)");
        assert_complex_eq(a[3], -5.0F, -6.0F, "A(2,2)");
    }
}

static void test_right_variable_forward(void) {
    TEST_SUITE("clasr_ right variable forward");
    TEST_CASE("right rotations update column pairs");
    {
        char side = 'R';
        char pivot = 'V';
        char direct = 'F';
        int m = 2;
        int n = 2;
        int lda = 2;
        float c[1] = {0.0F};
        float s[1] = {1.0F};
        float _Complex a[4] = {csetf(1.0F, 2.0F), csetf(3.0F, 4.0F), csetf(5.0F, 6.0F), csetf(7.0F, 8.0F)};

        clasr_(&side, &pivot, &direct, &m, &n, c, s, a, &lda);

        assert_complex_eq(a[0], 5.0F, 6.0F, "A(1,1)");
        assert_complex_eq(a[1], 7.0F, 8.0F, "A(2,1)");
        assert_complex_eq(a[2], -1.0F, -2.0F, "A(1,2)");
        assert_complex_eq(a[3], -3.0F, -4.0F, "A(2,2)");
    }
}

static void test_left_variable_backward(void) {
    TEST_SUITE("clasr_ left variable backward");
    TEST_CASE("backward order applies every rotation");
    {
        char side = 'L';
        char pivot = 'V';
        char direct = 'B';
        int m = 3;
        int n = 1;
        int lda = 3;
        float c[2] = {0.0F, 0.0F};
        float s[2] = {1.0F, 1.0F};
        float _Complex a[3] = {csetf(1.0F, 1.0F), csetf(2.0F, 2.0F), csetf(3.0F, 3.0F)};

        clasr_(&side, &pivot, &direct, &m, &n, c, s, a, &lda);

        assert_complex_eq(a[0], 3.0F, 3.0F, "A(1,1)");
        assert_complex_eq(a[1], -1.0F, -1.0F, "A(2,1)");
        assert_complex_eq(a[2], -2.0F, -2.0F, "A(3,1)");
    }
}

static void test_left_top_forward(void) {
    TEST_SUITE("clasr_ left top forward");
    TEST_CASE("top pivot rotates first row with each following row");
    {
        char side = 'L';
        char pivot = 'T';
        char direct = 'F';
        int m = 3;
        int n = 1;
        int lda = 3;
        float c[2] = {0.0F, 0.0F};
        float s[2] = {1.0F, 1.0F};
        float _Complex a[3] = {csetf(1.0F, 1.0F), csetf(2.0F, 2.0F), csetf(3.0F, 3.0F)};

        clasr_(&side, &pivot, &direct, &m, &n, c, s, a, &lda);

        assert_complex_eq(a[0], 3.0F, 3.0F, "A(1,1)");
        assert_complex_eq(a[1], -1.0F, -1.0F, "A(2,1)");
        assert_complex_eq(a[2], -2.0F, -2.0F, "A(3,1)");
    }
}

static void test_right_bottom_forward(void) {
    TEST_SUITE("clasr_ right bottom forward");
    TEST_CASE("bottom pivot rotates each column with the last column");
    {
        char side = 'R';
        char pivot = 'B';
        char direct = 'F';
        int m = 1;
        int n = 3;
        int lda = 1;
        float c[2] = {0.0F, 0.0F};
        float s[2] = {1.0F, 1.0F};
        float _Complex a[3] = {csetf(1.0F, 1.0F), csetf(2.0F, 2.0F), csetf(3.0F, 3.0F)};

        clasr_(&side, &pivot, &direct, &m, &n, c, s, a, &lda);

        assert_complex_eq(a[0], 3.0F, 3.0F, "A(1,1)");
        assert_complex_eq(a[1], -1.0F, -1.0F, "A(1,2)");
        assert_complex_eq(a[2], -2.0F, -2.0F, "A(1,3)");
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
    print_test_summary("clasr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
