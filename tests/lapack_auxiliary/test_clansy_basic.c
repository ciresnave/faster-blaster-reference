/* Test for clansy_ - Complex symmetric matrix norm (single precision) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

/* Use float _Complex via builtins */
typedef float _Complex fcomplex;

extern float clansy_(const char *norm, const char *uplo, const int *n, const fcomplex *a, const int *lda, float *work);

#define TOL 1e-5f
#define FC(r, i) ((fcomplex)__builtin_complex((float)(r), (float)(i)))

static void test_n0(void) {
    TEST_SUITE("clansy_ n=0");
    int n = 0, lda = 1;
    float work[1];
    fcomplex A[1] = {FC(99, 0)};

    TEST_CASE("All norms n=0");
    ASSERT_EQ_FLT(clansy_("M", "U", &n, A, &lda, work), 0.0f, TOL, "Max n=0");
    ASSERT_EQ_FLT(clansy_("F", "U", &n, A, &lda, work), 0.0f, TOL, "Frobenius n=0");
    ASSERT_EQ_FLT(clansy_("1", "U", &n, A, &lda, work), 0.0f, TOL, "1-norm n=0");
    ASSERT_EQ_FLT(clansy_("I", "U", &n, A, &lda, work), 0.0f, TOL, "Inf n=0");
}

static void test_n1(void) {
    TEST_SUITE("clansy_ n=1");
    int n = 1, lda = 1;
    float work[1];
    fcomplex A[1] = {FC(3, 4)}; /* |3+4i| = 5 */

    TEST_CASE("All norms n=1");
    ASSERT_EQ_FLT(clansy_("M", "U", &n, A, &lda, work), 5.0f, TOL, "Max n=1 = 5");
    ASSERT_EQ_FLT(clansy_("F", "U", &n, A, &lda, work), 5.0f, TOL, "Frobenius n=1 = 5");
    ASSERT_EQ_FLT(clansy_("1", "U", &n, A, &lda, work), 5.0f, TOL, "1-norm n=1 = 5");
    ASSERT_EQ_FLT(clansy_("I", "U", &n, A, &lda, work), 5.0f, TOL, "Inf n=1 = 5");
}

static void test_2x2_upper_real(void) {
    TEST_SUITE("clansy_ 2x2 upper real");
    /* Same as real SLANSY test: A = [1 2; 2 4] with complex entries (no imag part) */
    int n = 2, lda = 2;
    float work[2];
    fcomplex A[4] = {FC(1, 0), FC(0, 0), FC(2, 0), FC(4, 0)}; /* upper */

    TEST_CASE("Max norm 2x2 real upper");
    ASSERT_EQ_FLT(clansy_("M", "U", &n, A, &lda, work), 4.0f, TOL, "Max = 4");

    TEST_CASE("Frobenius norm 2x2 real upper");
    /* diag: 1+16=17, off-diag: 2*4=8, total=25, sqrt=5 */
    ASSERT_EQ_FLT(clansy_("F", "U", &n, A, &lda, work), 5.0f, TOL, "Frobenius = 5");

    TEST_CASE("1-norm 2x2 real upper");
    /* row sums: |1|+|2|=3, |2|+|4|=6 -> max=6 */
    ASSERT_EQ_FLT(clansy_("1", "U", &n, A, &lda, work), 6.0f, TOL, "1-norm = 6");
}

static void test_2x2_upper_complex(void) {
    TEST_SUITE("clansy_ 2x2 upper complex");
    /* A = [1+i  2+3i; 2+3i  4-i] (symmetric, NOT Hermitian)
     * Upper storage: A[0,0]=1+i, A[0,1]=2+3i, A[1,1]=4-i
     */
    int n = 2, lda = 2;
    float work[2];
    fcomplex A[4] = {FC(1, 1), FC(0, 0), FC(2, 3), FC(4, -1)};

    float abs00 = sqrtf(1.0f + 1.0f);  /* |1+i| = sqrt(2) */
    float abs01 = sqrtf(4.0f + 9.0f);  /* |2+3i| = sqrt(13) */
    float abs11 = sqrtf(16.0f + 1.0f); /* |4-i| = sqrt(17) */

    TEST_CASE("Max norm 2x2 complex upper");
    float expected_max = abs11; /* sqrt(17) > sqrt(13) > sqrt(2) */
    ASSERT_EQ_FLT(clansy_("M", "U", &n, A, &lda, work), expected_max, TOL, "Max norm");

    TEST_CASE("Frobenius norm 2x2 complex upper");
    /* |A|_F^2 = |a00|^2 + 2*|a01|^2 + |a11|^2 = 2 + 2*13 + 17 = 45 */
    float expected_frob = sqrtf(45.0f);
    ASSERT_EQ_FLT(clansy_("F", "U", &n, A, &lda, work), expected_frob, TOL, "Frobenius norm");

    TEST_CASE("1-norm 2x2 complex upper");
    /* row sums: |a00|+|a01| = sqrt(2)+sqrt(13), |a01|+|a11| = sqrt(13)+sqrt(17) */
    float row0 = abs00 + abs01;
    float row1 = abs01 + abs11;
    float expected_1 = (row0 > row1) ? row0 : row1;
    ASSERT_EQ_FLT(clansy_("1", "U", &n, A, &lda, work), expected_1, TOL, "1-norm");
}

static void test_2x2_lower(void) {
    TEST_SUITE("clansy_ 2x2 lower");
    /* A = [1+i 2+3i; 2+3i 4-i] lower storage */
    int n = 2, lda = 2;
    float work[2];
    fcomplex A[4] = {FC(1, 1), FC(2, 3), FC(0, 0), FC(4, -1)};

    float abs01 = sqrtf(13.0f);
    float abs11 = sqrtf(17.0f);

    TEST_CASE("Max norm 2x2 lower");
    ASSERT_EQ_FLT(clansy_("M", "L", &n, A, &lda, work), abs11, TOL, "Max norm lower");

    TEST_CASE("Frobenius norm 2x2 lower");
    ASSERT_EQ_FLT(clansy_("F", "L", &n, A, &lda, work), sqrtf(45.0f), TOL, "Frobenius lower");

    TEST_CASE("1-norm 2x2 lower");
    float expected_1 = abs01 + abs11; /* max row sum */
    ASSERT_EQ_FLT(clansy_("1", "L", &n, A, &lda, work), expected_1, TOL, "1-norm lower");
}

static void test_3x3_upper(void) {
    TEST_SUITE("clansy_ 3x3 upper");
    /* A = [2  1+i  0;  1+i  3  2-i;  0  2-i  1]
     * Symmetric (A[i,j] = A[j,i], no conjugation).
     * Upper storage col-major:
     *   col0: {2, *, *}
     *   col1: {1+i, 3, *}
     *   col2: {0, 2-i, 1}
     */
    int n = 3, lda = 3;
    float work[3];
    fcomplex A[9] = {
        FC(2, 0), FC(0, 0),  FC(0, 0), /* col 0 */
        FC(1, 1), FC(3, 0),  FC(0, 0), /* col 1 */
        FC(0, 0), FC(2, -1), FC(1, 0)  /* col 2 */
    };

    float abs01 = sqrtf(2.0f); /* |1+i| */
    float abs11 = 3.0f;
    float abs12 = sqrtf(5.0f); /* |2-i| */

    TEST_CASE("Max norm 3x3 upper");
    float expected_max = abs11; /* 3 is the largest */
    ASSERT_EQ_FLT(clansy_("M", "U", &n, A, &lda, work), expected_max, TOL, "Max = 3");

    TEST_CASE("Frobenius norm 3x3 upper");
    /* F^2 = |a00|^2 + |a11|^2 + |a22|^2 + 2*(|a01|^2 + |a02|^2 + |a12|^2)
     *      = 4 + 9 + 1 + 2*(2 + 0 + 5) = 14 + 14 = 28 */
    float expected_frob = sqrtf(28.0f);
    ASSERT_EQ_FLT(clansy_("F", "U", &n, A, &lda, work), expected_frob, TOL, "Frobenius 3x3");

    TEST_CASE("1-norm 3x3 upper");
    /* Row sums:
     * row0: |a00|+|a01|+|a02| = 2 + sqrt(2) + 0 = 3.414
     * row1: |a01|+|a11|+|a12| = sqrt(2) + 3 + sqrt(5) = 5.650
     * row2: |a02|+|a12|+|a22| = 0 + sqrt(5) + 1 = 3.236
     * max = row1 */
    float expected_1 = abs01 + abs11 + abs12;
    ASSERT_EQ_FLT(clansy_("1", "U", &n, A, &lda, work), expected_1, TOL, "1-norm 3x3");
}

static void test_identity_complex(void) {
    TEST_SUITE("clansy_ identity");
    int n = 3, lda = 3;
    float work[3];
    fcomplex A[9] = {FC(1, 0), FC(0, 0), FC(0, 0), FC(0, 0), FC(1, 0), FC(0, 0), FC(0, 0), FC(0, 0), FC(1, 0)};

    TEST_CASE("Identity norms");
    ASSERT_EQ_FLT(clansy_("M", "U", &n, A, &lda, work), 1.0f, TOL, "Max I = 1");
    ASSERT_EQ_FLT(clansy_("F", "U", &n, A, &lda, work), sqrtf(3.0f), TOL, "Frobenius I = sqrt(3)");
    ASSERT_EQ_FLT(clansy_("1", "U", &n, A, &lda, work), 1.0f, TOL, "1-norm I = 1");
    ASSERT_EQ_FLT(clansy_("I", "U", &n, A, &lda, work), 1.0f, TOL, "Inf I = 1");
}

static void test_case_insensitive(void) {
    TEST_SUITE("clansy_ case insensitivity");
    int n = 2, lda = 2;
    float work[2];
    fcomplex A[4] = {FC(1, 2), FC(0, 0), FC(3, 1), FC(2, 0)};

    TEST_CASE("Case insensitive norms");
    ASSERT_EQ_FLT(clansy_("M", "U", &n, A, &lda, work), clansy_("m", "U", &n, A, &lda, work), TOL, "m");
    ASSERT_EQ_FLT(clansy_("F", "U", &n, A, &lda, work), clansy_("f", "U", &n, A, &lda, work), TOL, "f");
    ASSERT_EQ_FLT(clansy_("1", "U", &n, A, &lda, work), clansy_("o", "U", &n, A, &lda, work), TOL, "o=1");
    ASSERT_EQ_FLT(clansy_("I", "U", &n, A, &lda, work), clansy_("i", "U", &n, A, &lda, work), TOL, "i");
}

static void test_diagonal_imaginary(void) {
    TEST_SUITE("clansy_ diagonal with imaginary parts");
    /* For symmetric (not Hermitian), diagonal elements CAN have imaginary parts */
    int n = 2, lda = 2;
    float work[2];
    fcomplex A[4] = {FC(0, 3), FC(0, 0), FC(0, 0), FC(0, 4)}; /* diagonal: 3i, 4i */

    TEST_CASE("Max norm diagonal imaginary");
    ASSERT_EQ_FLT(clansy_("M", "U", &n, A, &lda, work), 4.0f, TOL, "Max = 4");

    TEST_CASE("Frobenius norm diagonal imaginary");
    /* F^2 = 9 + 16 = 25, sqrt = 5 */
    ASSERT_EQ_FLT(clansy_("F", "U", &n, A, &lda, work), 5.0f, TOL, "Frobenius = 5");

    TEST_CASE("1-norm diagonal imaginary");
    ASSERT_EQ_FLT(clansy_("1", "U", &n, A, &lda, work), 4.0f, TOL, "1-norm = 4");
}

int main(void) {
    test_n0();
    test_n1();
    test_2x2_upper_real();
    test_2x2_upper_complex();
    test_2x2_lower();
    test_3x3_upper();
    test_identity_complex();
    test_case_insensitive();
    test_diagonal_imaginary();
    print_test_summary("clansy_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
