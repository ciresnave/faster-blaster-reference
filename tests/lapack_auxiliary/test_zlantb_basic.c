/* Test for zlantb_ - complex triangular band matrix norm */
#include "../test_common.h"
#include <math.h>

extern double zlantb_(char *norm, char *uplo, char *diag, int *n, int *k, double _Complex *ab, int *ldab,
                      double *rwork);

#define TOL 1.0e-12

static void test_quick_return(void) {
    TEST_SUITE("zlantb_ quick return");
    char norm = 'M';
    char uplo = 'U';
    char diag = 'N';
    int n = 0;
    int k = 0;
    int ldab = 1;
    double _Complex ab[1] = {0.0 + (0.0 * _Complex_I)};
    double rwork[1] = {0.0};

    TEST_CASE("Empty band matrix returns zero");
    ASSERT_EQ_DBL(zlantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, rwork), 0.0, TOL, "quick return");
}

static void test_upper_nonunit(void) {
    TEST_SUITE("zlantb_ upper non-unit");
    int n = 4;
    int k = 1;
    int ldab = 2;
    double _Complex ab[8] = {0.0 + (0.0 * _Complex_I), 2.0 + (0.0 * _Complex_I),  1.0 + (2.0 * _Complex_I),
                             3.0 - (4.0 * _Complex_I), -2.0 + (0.0 * _Complex_I), -1.0 + (0.0 * _Complex_I),
                             4.0 - (3.0 * _Complex_I), -8.0 + (6.0 * _Complex_I)};
    double rwork[4] = {0.0, 0.0, 0.0, 0.0};

    TEST_CASE("Upper band norms");
    ASSERT_EQ_DBL(zlantb_(&(char){'M'}, &(char){'U'}, &(char){'N'}, &n, &k, ab, &ldab, rwork), 10.0, TOL, "max upper");
    ASSERT_EQ_DBL(zlantb_(&(char){'1'}, &(char){'U'}, &(char){'N'}, &n, &k, ab, &ldab, rwork), 15.0, TOL, "one upper");
    ASSERT_EQ_DBL(zlantb_(&(char){'I'}, &(char){'U'}, &(char){'N'}, &n, &k, ab, &ldab, rwork), 10.0, TOL, "inf upper");
    ASSERT_EQ_DBL(zlantb_(&(char){'F'}, &(char){'U'}, &(char){'N'}, &n, &k, ab, &ldab, rwork), sqrt(164.0), TOL,
                  "fro upper");
}

static void test_lower_unit_case_insensitive(void) {
    TEST_SUITE("zlantb_ lower unit");
    int n = 4;
    int k = 1;
    int ldab = 2;
    double _Complex ab[8] = {9.0 + (9.0 * _Complex_I),  1.0 + (2.0 * _Complex_I), 8.0 - (8.0 * _Complex_I),
                             -3.0 + (4.0 * _Complex_I), 7.0 + (1.0 * _Complex_I), 2.0 - (1.0 * _Complex_I),
                             5.0 + (0.0 * _Complex_I),  0.0 + (0.0 * _Complex_I)};
    double rwork[4] = {0.0, 0.0, 0.0, 0.0};

    TEST_CASE("Lowercase flags and unit diagonal");
    ASSERT_EQ_DBL(zlantb_(&(char){'m'}, &(char){'l'}, &(char){'u'}, &n, &k, ab, &ldab, rwork), 5.0, TOL,
                  "max lower unit");
    ASSERT_EQ_DBL(zlantb_(&(char){'o'}, &(char){'l'}, &(char){'u'}, &n, &k, ab, &ldab, rwork), 6.0, TOL,
                  "one lower unit");
    ASSERT_EQ_DBL(zlantb_(&(char){'i'}, &(char){'l'}, &(char){'u'}, &n, &k, ab, &ldab, rwork), 6.0, TOL,
                  "inf lower unit");
    ASSERT_EQ_DBL(zlantb_(&(char){'e'}, &(char){'l'}, &(char){'u'}, &n, &k, ab, &ldab, rwork), sqrt(39.0), TOL,
                  "fro lower unit");
}

int main(void) {
    srand(42);
    test_quick_return();
    test_upper_nonunit();
    test_lower_unit_case_insensitive();
    print_test_summary("zlantb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
