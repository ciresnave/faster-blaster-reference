/* Test for dlantr_ - triangular matrix norm (double precision) */
#include "../test_common.h"
#include <math.h>

extern double dlantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n, const double *a,
                      const int *lda, double *work);

#define TOL 1.0e-12

static void test_quick_return(void) {
    TEST_SUITE("dlantr_ quick return");
    int m = 0;
    int n = 0;
    int lda = 1;
    double a[1] = {42.0};
    double work[1] = {0.0};

    TEST_CASE("All norms return zero for empty matrix");
    ASSERT_EQ_DBL(dlantr_("M", "U", "N", &m, &n, a, &lda, work), 0.0, TOL, "M empty");
    ASSERT_EQ_DBL(dlantr_("1", "U", "N", &m, &n, a, &lda, work), 0.0, TOL, "1 empty");
    ASSERT_EQ_DBL(dlantr_("I", "U", "N", &m, &n, a, &lda, work), 0.0, TOL, "I empty");
    ASSERT_EQ_DBL(dlantr_("F", "U", "N", &m, &n, a, &lda, work), 0.0, TOL, "F empty");
}

static void test_upper_nonunit(void) {
    TEST_SUITE("dlantr_ upper non-unit");
    int m = 3;
    int n = 3;
    int lda = 3;
    double work[3] = {0.0, 0.0, 0.0};
    double a[9] = {2.0, 0.0, 0.0, -1.0, 5.0, 0.0, 3.0, -2.0, 4.0};

    TEST_CASE("Upper non-unit norms");
    ASSERT_EQ_DBL(dlantr_("M", "U", "N", &m, &n, a, &lda, work), 5.0, TOL, "Max upper");
    ASSERT_EQ_DBL(dlantr_("1", "U", "N", &m, &n, a, &lda, work), 9.0, TOL, "One upper");
    ASSERT_EQ_DBL(dlantr_("O", "U", "N", &m, &n, a, &lda, work), 9.0, TOL, "O upper");
    ASSERT_EQ_DBL(dlantr_("I", "U", "N", &m, &n, a, &lda, work), 7.0, TOL, "Inf upper");
    ASSERT_EQ_DBL(dlantr_("F", "U", "N", &m, &n, a, &lda, work), sqrt(59.0), TOL, "F upper");
    ASSERT_EQ_DBL(dlantr_("E", "U", "N", &m, &n, a, &lda, work), sqrt(59.0), TOL, "E upper");
}

static void test_lower_unit(void) {
    TEST_SUITE("dlantr_ lower unit");
    int m = 3;
    int n = 3;
    int lda = 3;
    double work[3] = {0.0, 0.0, 0.0};
    double a[9] = {9.0, -2.0, 3.0, 0.0, 8.0, -4.0, 0.0, 0.0, 7.0};

    TEST_CASE("Lower unit diagonal ignores stored diagonal");
    ASSERT_EQ_DBL(dlantr_("M", "L", "U", &m, &n, a, &lda, work), 4.0, TOL, "Max lower unit");
    ASSERT_EQ_DBL(dlantr_("1", "L", "U", &m, &n, a, &lda, work), 6.0, TOL, "One lower unit");
    ASSERT_EQ_DBL(dlantr_("I", "L", "U", &m, &n, a, &lda, work), 8.0, TOL, "Inf lower unit");
    ASSERT_EQ_DBL(dlantr_("F", "L", "U", &m, &n, a, &lda, work), sqrt(32.0), TOL, "F lower unit");
}

static void test_case_insensitive_and_lda(void) {
    TEST_SUITE("dlantr_ case and lda");
    int m = 2;
    int n = 3;
    int lda = 4;
    double work[3] = {0.0, 0.0, 0.0};
    double a[12] = {1.0, 0.0, 0.0, 0.0, -2.0, 3.0, 0.0, 0.0, 4.0, -5.0, 0.0, 0.0};

    TEST_CASE("Lowercase norm/uplo/diag and lda>m");
    ASSERT_EQ_DBL(dlantr_("m", "u", "n", &m, &n, a, &lda, work), 5.0, TOL, "m lower-case");
    ASSERT_EQ_DBL(dlantr_("o", "u", "n", &m, &n, a, &lda, work), 9.0, TOL, "o lower-case");
    ASSERT_EQ_DBL(dlantr_("i", "u", "n", &m, &n, a, &lda, work), 8.0, TOL, "i lower-case");
    ASSERT_EQ_DBL(dlantr_("e", "u", "n", &m, &n, a, &lda, work), sqrt(55.0), TOL, "e lower-case");
}

int main(void) {
    srand(42);
    test_quick_return();
    test_upper_nonunit();
    test_lower_unit();
    test_case_insensitive_and_lda();
    print_test_summary("dlantr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
