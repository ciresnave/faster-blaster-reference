/* Test for zlantr_ - triangular matrix norm (complex double precision) */
#include "../test_common.h"
#include <math.h>

extern double zlantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n,
                      const double _Complex *a, const int *lda, double *work);

#define TOL 1.0e-12

static void test_quick_return(void) {
    TEST_SUITE("zlantr_ quick return");
    int m = 0;
    int n = 0;
    int lda = 1;
    double _Complex a[1] = {0.0 + (0.0 * _Complex_I)};
    double work[1] = {0.0};

    TEST_CASE("All norms return zero for empty matrix");
    ASSERT_EQ_DBL(zlantr_("M", "U", "N", &m, &n, a, &lda, work), 0.0, TOL, "M empty");
    ASSERT_EQ_DBL(zlantr_("1", "U", "N", &m, &n, a, &lda, work), 0.0, TOL, "1 empty");
    ASSERT_EQ_DBL(zlantr_("I", "U", "N", &m, &n, a, &lda, work), 0.0, TOL, "I empty");
    ASSERT_EQ_DBL(zlantr_("F", "U", "N", &m, &n, a, &lda, work), 0.0, TOL, "F empty");
}

static void test_upper_nonunit(void) {
    TEST_SUITE("zlantr_ upper non-unit");
    int m = 3;
    int n = 3;
    int lda = 3;
    double work[3] = {0.0, 0.0, 0.0};
    double _Complex a[9] = {2.0 + (0.0 * _Complex_I),  0.0 + (0.0 * _Complex_I),  0.0 + (0.0 * _Complex_I),
                            -1.0 + (2.0 * _Complex_I), 3.0 - (4.0 * _Complex_I),  0.0 + (0.0 * _Complex_I),
                            1.0 - (1.0 * _Complex_I),  -2.0 + (0.0 * _Complex_I), -6.0 + (8.0 * _Complex_I)};

    TEST_CASE("Upper non-unit norms");
    ASSERT_EQ_DBL(zlantr_("M", "U", "N", &m, &n, a, &lda, work), 10.0, TOL, "Max upper");
    ASSERT_EQ_DBL(zlantr_("1", "U", "N", &m, &n, a, &lda, work), 13.4142135623730951, TOL, "One upper");
    ASSERT_EQ_DBL(zlantr_("O", "U", "N", &m, &n, a, &lda, work), 13.4142135623730951, TOL, "O upper");
    ASSERT_EQ_DBL(zlantr_("I", "U", "N", &m, &n, a, &lda, work), 10.0, TOL, "Inf upper");
    ASSERT_EQ_DBL(zlantr_("F", "U", "N", &m, &n, a, &lda, work), sqrt(140.0), TOL, "F upper");
    ASSERT_EQ_DBL(zlantr_("E", "U", "N", &m, &n, a, &lda, work), sqrt(140.0), TOL, "E upper");
}

static void test_lower_unit(void) {
    TEST_SUITE("zlantr_ lower unit");
    int m = 3;
    int n = 3;
    int lda = 3;
    double work[3] = {0.0, 0.0, 0.0};
    double _Complex a[9] = {9.0 + (9.0 * _Complex_I), 1.0 + (2.0 * _Complex_I), -3.0 + (4.0 * _Complex_I),
                            0.0 + (0.0 * _Complex_I), 8.0 - (8.0 * _Complex_I), 2.0 - (1.0 * _Complex_I),
                            0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 7.0 + (1.0 * _Complex_I)};

    TEST_CASE("Lower unit diagonal ignores stored diagonal");
    ASSERT_EQ_DBL(zlantr_("M", "L", "U", &m, &n, a, &lda, work), 5.0, TOL, "Max lower unit");
    ASSERT_EQ_DBL(zlantr_("1", "L", "U", &m, &n, a, &lda, work), 8.2360679774997898, TOL, "One lower unit");
    ASSERT_EQ_DBL(zlantr_("I", "L", "U", &m, &n, a, &lda, work), 8.2360679774997898, TOL, "Inf lower unit");
    ASSERT_EQ_DBL(zlantr_("F", "L", "U", &m, &n, a, &lda, work), sqrt(38.0), TOL, "F lower unit");
}

static void test_case_insensitive_and_lda(void) {
    TEST_SUITE("zlantr_ case and lda");
    int m = 2;
    int n = 3;
    int lda = 4;
    double work[3] = {0.0, 0.0, 0.0};
    double _Complex a[12] = {1.0 + (1.0 * _Complex_I),   0.0 + (0.0 * _Complex_I),  0.0 + (0.0 * _Complex_I),
                             0.0 + (0.0 * _Complex_I),   -2.0 + (0.0 * _Complex_I), 3.0 + (4.0 * _Complex_I),
                             0.0 + (0.0 * _Complex_I),   0.0 + (0.0 * _Complex_I),  4.0 - (3.0 * _Complex_I),
                             -5.0 + (12.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),  0.0 + (0.0 * _Complex_I)};

    TEST_CASE("Lowercase norm/uplo/diag and lda>m");
    ASSERT_EQ_DBL(zlantr_("m", "u", "n", &m, &n, a, &lda, work), 13.0, TOL, "m lower-case");
    ASSERT_EQ_DBL(zlantr_("o", "u", "n", &m, &n, a, &lda, work), 18.0, TOL, "o lower-case");
    ASSERT_EQ_DBL(zlantr_("i", "u", "n", &m, &n, a, &lda, work), 18.0, TOL, "i lower-case");
    ASSERT_EQ_DBL(zlantr_("e", "u", "n", &m, &n, a, &lda, work), 15.0, TOL, "e lower-case");
}

int main(void) {
    srand(42);
    test_quick_return();
    test_upper_nonunit();
    test_lower_unit();
    test_case_insensitive_and_lda();
    print_test_summary("zlantr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
