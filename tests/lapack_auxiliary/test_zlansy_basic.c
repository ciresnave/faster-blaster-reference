/* Test for zlansy_ - Complex symmetric matrix norm (double precision) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

typedef double _Complex dcomplex;

extern double zlansy_(const char *norm, const char *uplo, const int *n, const dcomplex *a, const int *lda,
                      double *work);

#define TOL 1e-12
#define ZC(r, i) ((dcomplex)__builtin_complex((double)(r), (double)(i)))

static void test_n0(void) {
    TEST_SUITE("zlansy_ n=0");
    int n = 0, lda = 1;
    double work[1];
    dcomplex A[1] = {ZC(99, 0)};

    TEST_CASE("All norms n=0");
    ASSERT_EQ_DBL(zlansy_("M", "U", &n, A, &lda, work), 0.0, TOL, "Max n=0");
    ASSERT_EQ_DBL(zlansy_("F", "U", &n, A, &lda, work), 0.0, TOL, "Frobenius n=0");
    ASSERT_EQ_DBL(zlansy_("1", "U", &n, A, &lda, work), 0.0, TOL, "1-norm n=0");
    ASSERT_EQ_DBL(zlansy_("I", "U", &n, A, &lda, work), 0.0, TOL, "Inf n=0");
}

static void test_n1(void) {
    TEST_SUITE("zlansy_ n=1");
    int n = 1, lda = 1;
    double work[1];
    dcomplex A[1] = {ZC(3, 4)}; /* |3+4i| = 5 */

    TEST_CASE("All norms n=1");
    ASSERT_EQ_DBL(zlansy_("M", "U", &n, A, &lda, work), 5.0, TOL, "Max n=1 = 5");
    ASSERT_EQ_DBL(zlansy_("F", "U", &n, A, &lda, work), 5.0, TOL, "Frobenius n=1 = 5");
    ASSERT_EQ_DBL(zlansy_("1", "U", &n, A, &lda, work), 5.0, TOL, "1-norm n=1 = 5");
    ASSERT_EQ_DBL(zlansy_("I", "U", &n, A, &lda, work), 5.0, TOL, "Inf n=1 = 5");
}

static void test_2x2_upper_complex(void) {
    TEST_SUITE("zlansy_ 2x2 upper complex");
    /* A = [1+i  2+3i; 2+3i  4-i] symmetric */
    int n = 2, lda = 2;
    double work[2];
    dcomplex A[4] = {ZC(1, 1), ZC(0, 0), ZC(2, 3), ZC(4, -1)};

    double abs01 = sqrt(13.0); /* |2+3i| */
    double abs11 = sqrt(17.0); /* |4-i| */

    TEST_CASE("Max norm 2x2 complex upper");
    ASSERT_EQ_DBL(zlansy_("M", "U", &n, A, &lda, work), abs11, TOL, "Max norm");

    TEST_CASE("Frobenius norm 2x2 complex upper");
    /* |a00|^2 + 2*|a01|^2 + |a11|^2 = 2 + 26 + 17 = 45 */
    ASSERT_EQ_DBL(zlansy_("F", "U", &n, A, &lda, work), sqrt(45.0), TOL, "Frobenius");

    TEST_CASE("1-norm 2x2 complex upper");
    /* row sums: sqrt(2)+sqrt(13), sqrt(13)+sqrt(17) -> max = sqrt(13)+sqrt(17) */
    double expected_1 = abs01 + abs11;
    ASSERT_EQ_DBL(zlansy_("1", "U", &n, A, &lda, work), expected_1, TOL, "1-norm");
}

static void test_2x2_lower(void) {
    TEST_SUITE("zlansy_ 2x2 lower");
    /* Same matrix, lower storage: col0 = {1+i, 2+3i}, col1 = {*, 4-i} */
    int n = 2, lda = 2;
    double work[2];
    dcomplex A[4] = {ZC(1, 1), ZC(2, 3), ZC(0, 0), ZC(4, -1)};

    double abs01 = sqrt(13.0);
    double abs11 = sqrt(17.0);

    TEST_CASE("Max norm 2x2 lower");
    ASSERT_EQ_DBL(zlansy_("M", "L", &n, A, &lda, work), abs11, TOL, "Max lower");

    TEST_CASE("Frobenius norm 2x2 lower");
    ASSERT_EQ_DBL(zlansy_("F", "L", &n, A, &lda, work), sqrt(45.0), TOL, "Frobenius lower");

    TEST_CASE("1-norm 2x2 lower");
    ASSERT_EQ_DBL(zlansy_("1", "L", &n, A, &lda, work), abs01 + abs11, TOL, "1-norm lower");
}

static void test_3x3_upper(void) {
    TEST_SUITE("zlansy_ 3x3 upper");
    /* A = [2  1+i  0;  1+i  3  2-i;  0  2-i  1] */
    int n = 3, lda = 3;
    double work[3];
    dcomplex A[9] = {ZC(2, 0), ZC(0, 0), ZC(0, 0), ZC(1, 1), ZC(3, 0), ZC(0, 0), ZC(0, 0), ZC(2, -1), ZC(1, 0)};

    double abs01 = sqrt(2.0);
    double abs11 = 3.0;
    double abs12 = sqrt(5.0);

    TEST_CASE("Max norm 3x3 upper");
    ASSERT_EQ_DBL(zlansy_("M", "U", &n, A, &lda, work), abs11, TOL, "Max = 3");

    TEST_CASE("Frobenius norm 3x3 upper");
    /* 4+9+1 + 2*(2+0+5) = 14+14 = 28 */
    ASSERT_EQ_DBL(zlansy_("F", "U", &n, A, &lda, work), sqrt(28.0), TOL, "Frobenius 3x3");

    TEST_CASE("1-norm 3x3 upper");
    double expected_1 = abs01 + abs11 + abs12;
    ASSERT_EQ_DBL(zlansy_("1", "U", &n, A, &lda, work), expected_1, TOL, "1-norm 3x3");
}

static void test_identity(void) {
    TEST_SUITE("zlansy_ identity");
    int n = 3, lda = 3;
    double work[3];
    dcomplex A[9] = {ZC(1, 0), ZC(0, 0), ZC(0, 0), ZC(0, 0), ZC(1, 0), ZC(0, 0), ZC(0, 0), ZC(0, 0), ZC(1, 0)};

    TEST_CASE("Identity norms");
    ASSERT_EQ_DBL(zlansy_("M", "U", &n, A, &lda, work), 1.0, TOL, "Max I = 1");
    ASSERT_EQ_DBL(zlansy_("F", "U", &n, A, &lda, work), sqrt(3.0), TOL, "Frobenius I");
    ASSERT_EQ_DBL(zlansy_("1", "U", &n, A, &lda, work), 1.0, TOL, "1-norm I = 1");
    ASSERT_EQ_DBL(zlansy_("I", "U", &n, A, &lda, work), 1.0, TOL, "Inf I = 1");
}

static void test_case_insensitive(void) {
    TEST_SUITE("zlansy_ case insensitivity");
    int n = 2, lda = 2;
    double work[2];
    dcomplex A[4] = {ZC(1, 2), ZC(0, 0), ZC(3, 1), ZC(2, 0)};

    TEST_CASE("Case insensitive norms");
    ASSERT_EQ_DBL(zlansy_("M", "U", &n, A, &lda, work), zlansy_("m", "U", &n, A, &lda, work), TOL, "m");
    ASSERT_EQ_DBL(zlansy_("F", "U", &n, A, &lda, work), zlansy_("f", "U", &n, A, &lda, work), TOL, "f");
    ASSERT_EQ_DBL(zlansy_("1", "U", &n, A, &lda, work), zlansy_("o", "U", &n, A, &lda, work), TOL, "o=1");
    ASSERT_EQ_DBL(zlansy_("I", "U", &n, A, &lda, work), zlansy_("i", "U", &n, A, &lda, work), TOL, "i");
}

static void test_diagonal_imaginary(void) {
    TEST_SUITE("zlansy_ diagonal with imaginary parts");
    int n = 2, lda = 2;
    double work[2];
    dcomplex A[4] = {ZC(0, 3), ZC(0, 0), ZC(0, 0), ZC(0, 4)};

    TEST_CASE("Max norm diagonal imaginary");
    ASSERT_EQ_DBL(zlansy_("M", "U", &n, A, &lda, work), 4.0, TOL, "Max = 4");

    TEST_CASE("Frobenius norm diagonal imaginary");
    ASSERT_EQ_DBL(zlansy_("F", "U", &n, A, &lda, work), 5.0, TOL, "Frobenius = 5");

    TEST_CASE("1-norm diagonal imaginary");
    ASSERT_EQ_DBL(zlansy_("1", "U", &n, A, &lda, work), 4.0, TOL, "1-norm = 4");
}

int main(void) {
    test_n0();
    test_n1();
    test_2x2_upper_complex();
    test_2x2_lower();
    test_3x3_upper();
    test_identity();
    test_case_insensitive();
    test_diagonal_imaginary();
    print_test_summary("zlansy_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
