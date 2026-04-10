/* Test for dlansy_ - Symmetric matrix norm (double precision) */
#include "../test_common.h"
#include <math.h>
#include <stdio.h>

extern double dlansy_(const char *norm, const char *uplo, const int *n, const double *A, const int *lda, double *work);

#define TOL 1e-12

static double frobenius_sym(const double *A, int n, int lda, char uplo) {
    double sum = 0.0;
    for (int i = 0; i < n; i++)
        sum += A[i + i * lda] * A[i + i * lda];
    if (uplo == 'U') {
        for (int j = 1; j < n; j++)
            for (int i = 0; i < j; i++)
                sum += 2.0 * A[i + j * lda] * A[i + j * lda];
    } else {
        for (int j = 0; j < n - 1; j++)
            for (int i = j + 1; i < n; i++)
                sum += 2.0 * A[i + j * lda] * A[i + j * lda];
    }
    return sqrt(sum);
}

static double onenorm_sym(const double *A, int n, int lda, char uplo) {
    double mx = 0.0;
    for (int i = 0; i < n; i++) {
        double sum = 0.0;
        for (int j = 0; j < n; j++) {
            double v;
            if (uplo == 'U')
                v = (i <= j) ? A[i + j * lda] : A[j + i * lda];
            else
                v = (i >= j) ? A[i + j * lda] : A[j + i * lda];
            sum += fabs(v);
        }
        if (sum > mx)
            mx = sum;
    }
    return mx;
}

static void test_n0(void) {
    TEST_SUITE("dlansy_ n=0");
    int n = 0, lda = 1;
    double work[1];
    double A[1] = {99.0};

    TEST_CASE("All norms n=0");
    ASSERT_EQ_DBL(dlansy_("M", "U", &n, A, &lda, work), 0.0, TOL, "Max n=0");
    ASSERT_EQ_DBL(dlansy_("F", "U", &n, A, &lda, work), 0.0, TOL, "Frobenius n=0");
    ASSERT_EQ_DBL(dlansy_("1", "U", &n, A, &lda, work), 0.0, TOL, "1-norm n=0");
    ASSERT_EQ_DBL(dlansy_("I", "U", &n, A, &lda, work), 0.0, TOL, "Inf n=0");
}

static void test_n1(void) {
    TEST_SUITE("dlansy_ n=1");
    int n = 1, lda = 1;
    double work[1];
    double A[1] = {-7.25};

    TEST_CASE("All norms n=1");
    ASSERT_EQ_DBL(dlansy_("M", "U", &n, A, &lda, work), 7.25, TOL, "Max n=1");
    ASSERT_EQ_DBL(dlansy_("F", "U", &n, A, &lda, work), 7.25, TOL, "Frobenius n=1");
    ASSERT_EQ_DBL(dlansy_("1", "U", &n, A, &lda, work), 7.25, TOL, "1-norm n=1");
    ASSERT_EQ_DBL(dlansy_("I", "U", &n, A, &lda, work), 7.25, TOL, "Inf n=1");
}

static void test_3x3_upper(void) {
    TEST_SUITE("dlansy_ 3x3 upper");
    /* A = [2 -1 3; -1 5 -2; 3 -2 1] upper storage */
    int n = 3, lda = 3;
    double work[3];
    double A[9] = {2.0, 0.0, 0.0, -1.0, 5.0, 0.0, 3.0, -2.0, 1.0};

    TEST_CASE("Max norm 3x3 upper");
    ASSERT_EQ_DBL(dlansy_("M", "U", &n, A, &lda, work), 5.0, TOL, "Max = 5");

    TEST_CASE("Frobenius norm 3x3 upper");
    double expected_f = frobenius_sym(A, n, lda, 'U');
    ASSERT_EQ_DBL(dlansy_("F", "U", &n, A, &lda, work), expected_f, TOL, "Frobenius 3x3");
    ASSERT_EQ_DBL(expected_f, sqrt(58.0), TOL, "Frobenius = sqrt(58)");

    TEST_CASE("1-norm 3x3 upper");
    double expected_1 = onenorm_sym(A, n, lda, 'U');
    ASSERT_EQ_DBL(dlansy_("1", "U", &n, A, &lda, work), expected_1, TOL, "1-norm 3x3");
    ASSERT_EQ_DBL(expected_1, 8.0, TOL, "1-norm = 8");

    TEST_CASE("Inf = 1-norm for symmetric");
    ASSERT_EQ_DBL(dlansy_("I", "U", &n, A, &lda, work), expected_1, TOL, "Inf = 1-norm");

    TEST_CASE("O-norm = 1-norm");
    ASSERT_EQ_DBL(dlansy_("O", "U", &n, A, &lda, work), expected_1, TOL, "O = 1-norm");
}

static void test_3x3_lower(void) {
    TEST_SUITE("dlansy_ 3x3 lower");
    int n = 3, lda = 3;
    double work[3];
    double A[9] = {2.0, -1.0, 3.0, 0.0, 5.0, -2.0, 0.0, 0.0, 1.0};

    TEST_CASE("Max norm 3x3 lower");
    ASSERT_EQ_DBL(dlansy_("M", "L", &n, A, &lda, work), 5.0, TOL, "Max = 5");

    TEST_CASE("Frobenius norm 3x3 lower");
    ASSERT_EQ_DBL(dlansy_("F", "L", &n, A, &lda, work), sqrt(58.0), TOL, "Frobenius");

    TEST_CASE("1-norm 3x3 lower");
    ASSERT_EQ_DBL(dlansy_("1", "L", &n, A, &lda, work), 8.0, TOL, "1-norm");
}

static void test_identity(void) {
    TEST_SUITE("dlansy_ identity 4x4");
    int n = 4, lda = 4;
    double work[4];
    double A[16] = {0};
    for (int i = 0; i < 4; i++)
        A[i + i * 4] = 1.0;

    TEST_CASE("Identity norms");
    ASSERT_EQ_DBL(dlansy_("M", "U", &n, A, &lda, work), 1.0, TOL, "Max I = 1");
    ASSERT_EQ_DBL(dlansy_("F", "U", &n, A, &lda, work), 2.0, TOL, "Frobenius I = 2");
    ASSERT_EQ_DBL(dlansy_("1", "U", &n, A, &lda, work), 1.0, TOL, "1-norm I = 1");
    ASSERT_EQ_DBL(dlansy_("I", "U", &n, A, &lda, work), 1.0, TOL, "Inf I = 1");
}

static void test_case_insensitive(void) {
    TEST_SUITE("dlansy_ case insensitivity");
    int n = 2, lda = 2;
    double work[2];
    double A[4] = {3.0, 0.0, 1.0, 2.0};

    TEST_CASE("Norm letters");
    ASSERT_EQ_DBL(dlansy_("M", "U", &n, A, &lda, work), dlansy_("m", "U", &n, A, &lda, work), TOL, "m");
    ASSERT_EQ_DBL(dlansy_("F", "U", &n, A, &lda, work), dlansy_("f", "U", &n, A, &lda, work), TOL, "f");
    ASSERT_EQ_DBL(dlansy_("I", "U", &n, A, &lda, work), dlansy_("i", "U", &n, A, &lda, work), TOL, "i");
    ASSERT_EQ_DBL(dlansy_("1", "U", &n, A, &lda, work), dlansy_("o", "U", &n, A, &lda, work), TOL, "o=1");
}

static void test_lda_larger(void) {
    TEST_SUITE("dlansy_ lda > n");
    int n = 2, lda = 4;
    double work[2];
    double A[8] = {5.0, 0.0, 0.0, 0.0, 3.0, 7.0, 0.0, 0.0};

    TEST_CASE("Norms with lda>n");
    ASSERT_EQ_DBL(dlansy_("M", "U", &n, A, &lda, work), 7.0, TOL, "Max lda>n");
    ASSERT_EQ_DBL(dlansy_("F", "U", &n, A, &lda, work), sqrt(92.0), TOL, "Frobenius lda>n");
    ASSERT_EQ_DBL(dlansy_("1", "U", &n, A, &lda, work), 10.0, TOL, "1-norm lda>n");
}

int main(void) {
    test_n0();
    test_n1();
    test_3x3_upper();
    test_3x3_lower();
    test_identity();
    test_case_insensitive();
    test_lda_larger();
    print_test_summary("dlansy_");
    return global_stats.failed_tests > 0 ? 1 : 0;
}
