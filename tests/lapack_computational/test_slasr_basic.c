/* Test for slasr_ - apply sequence of plane rotations to a real matrix */
#include "../test_common.h"
#include <stdlib.h>

extern void slasr_(const char *side, const char *pivot, const char *direct, const int *m, const int *n, const float *c,
                   const float *s, float *a, const int *lda);

static const float k_tol = 1.0e-6F;

static void test_quick_return_zero_rows(void) {
    TEST_SUITE("slasr_ quick return");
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
        float a[2] = {7.0F, 9.0F};

        slasr_(&side, &pivot, &direct, &m, &n, c, s, a, &lda);

        ASSERT_EQ_FLT(a[0], 7.0F, k_tol, "a[0] unchanged");
        ASSERT_EQ_FLT(a[1], 9.0F, k_tol, "a[1] unchanged");
    }
}

static void test_left_variable_forward(void) {
    TEST_SUITE("slasr_ left variable forward");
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
        float a[4] = {1.0F, 3.0F, 2.0F, 4.0F};

        slasr_(&side, &pivot, &direct, &m, &n, c, s, a, &lda);

        ASSERT_EQ_FLT(a[0], 3.0F, k_tol, "A(1,1)");
        ASSERT_EQ_FLT(a[1], -1.0F, k_tol, "A(2,1)");
        ASSERT_EQ_FLT(a[2], 4.0F, k_tol, "A(1,2)");
        ASSERT_EQ_FLT(a[3], -2.0F, k_tol, "A(2,2)");
    }
}

static void test_right_variable_forward(void) {
    TEST_SUITE("slasr_ right variable forward");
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
        float a[4] = {1.0F, 3.0F, 2.0F, 4.0F};

        slasr_(&side, &pivot, &direct, &m, &n, c, s, a, &lda);

        ASSERT_EQ_FLT(a[0], 2.0F, k_tol, "A(1,1)");
        ASSERT_EQ_FLT(a[1], 4.0F, k_tol, "A(2,1)");
        ASSERT_EQ_FLT(a[2], -1.0F, k_tol, "A(1,2)");
        ASSERT_EQ_FLT(a[3], -3.0F, k_tol, "A(2,2)");
    }
}

static void test_left_variable_backward(void) {
    TEST_SUITE("slasr_ left variable backward");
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
        float a[3] = {1.0F, 2.0F, 3.0F};

        slasr_(&side, &pivot, &direct, &m, &n, c, s, a, &lda);

        ASSERT_EQ_FLT(a[0], 3.0F, k_tol, "A(1,1)");
        ASSERT_EQ_FLT(a[1], -1.0F, k_tol, "A(2,1)");
        ASSERT_EQ_FLT(a[2], -2.0F, k_tol, "A(3,1)");
    }
}

static void test_left_top_forward(void) {
    TEST_SUITE("slasr_ left top forward");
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
        float a[3] = {1.0F, 2.0F, 3.0F};

        slasr_(&side, &pivot, &direct, &m, &n, c, s, a, &lda);

        ASSERT_EQ_FLT(a[0], 3.0F, k_tol, "A(1,1)");
        ASSERT_EQ_FLT(a[1], -1.0F, k_tol, "A(2,1)");
        ASSERT_EQ_FLT(a[2], -2.0F, k_tol, "A(3,1)");
    }
}

static void test_right_bottom_forward(void) {
    TEST_SUITE("slasr_ right bottom forward");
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
        float a[3] = {1.0F, 2.0F, 3.0F};

        slasr_(&side, &pivot, &direct, &m, &n, c, s, a, &lda);

        ASSERT_EQ_FLT(a[0], 3.0F, k_tol, "A(1,1)");
        ASSERT_EQ_FLT(a[1], -1.0F, k_tol, "A(1,2)");
        ASSERT_EQ_FLT(a[2], -2.0F, k_tol, "A(1,3)");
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
    print_test_summary("slasr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
