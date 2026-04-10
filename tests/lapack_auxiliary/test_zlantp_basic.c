/* Test for zlantp_ - complex triangular packed matrix norm */
#include "../test_common.h"
#include <math.h>

extern double zlantp_(char *norm, char *uplo, char *diag, int *n, double _Complex *ap, double *rwork);

#define TOL 1.0e-12

static void test_quick_return(void) {
    TEST_SUITE("zlantp_ quick return");
    char norm = 'M';
    char uplo = 'U';
    char diag = 'N';
    int n = 0;
    double _Complex ap[1] = {0.0 + (0.0 * _Complex_I)};
    double rwork[1] = {0.0};

    TEST_CASE("Empty packed matrix returns zero");
    ASSERT_EQ_DBL(zlantp_(&norm, &uplo, &diag, &n, ap, rwork), 0.0, TOL, "quick return");
}

static void test_upper_nonunit(void) {
    TEST_SUITE("zlantp_ upper non-unit");
    int n = 3;
    double _Complex ap[6] = {2.0 + (0.0 * _Complex_I),  1.0 + (2.0 * _Complex_I), 3.0 - (4.0 * _Complex_I),
                             -2.0 + (0.0 * _Complex_I), 1.0 - (1.0 * _Complex_I), -8.0 + (6.0 * _Complex_I)};
    double rwork[3] = {0.0, 0.0, 0.0};

    TEST_CASE("Upper packed norms");
    ASSERT_EQ_DBL(zlantp_(&(char){'M'}, &(char){'U'}, &(char){'N'}, &n, ap, rwork), 10.0, TOL, "max upper");
    ASSERT_EQ_DBL(zlantp_(&(char){'1'}, &(char){'U'}, &(char){'N'}, &n, ap, rwork), 13.4142135623730951, TOL,
                  "one upper");
    ASSERT_EQ_DBL(zlantp_(&(char){'I'}, &(char){'U'}, &(char){'N'}, &n, ap, rwork), 10.0, TOL, "inf upper");
    ASSERT_EQ_DBL(zlantp_(&(char){'F'}, &(char){'U'}, &(char){'N'}, &n, ap, rwork), sqrt(140.0), TOL, "fro upper");
}

static void test_lower_unit_case_insensitive(void) {
    TEST_SUITE("zlantp_ lower unit");
    int n = 3;
    double _Complex ap[6] = {9.0 + (9.0 * _Complex_I), 1.0 + (2.0 * _Complex_I), -3.0 + (4.0 * _Complex_I),
                             8.0 - (8.0 * _Complex_I), 2.0 - (1.0 * _Complex_I), 7.0 + (1.0 * _Complex_I)};
    double rwork[3] = {0.0, 0.0, 0.0};

    TEST_CASE("Lowercase flags and unit diagonal");
    ASSERT_EQ_DBL(zlantp_(&(char){'m'}, &(char){'l'}, &(char){'u'}, &n, ap, rwork), 5.0, TOL, "max lower unit");
    ASSERT_EQ_DBL(zlantp_(&(char){'o'}, &(char){'l'}, &(char){'u'}, &n, ap, rwork), 8.2360679774997898, TOL,
                  "one lower unit");
    ASSERT_EQ_DBL(zlantp_(&(char){'i'}, &(char){'l'}, &(char){'u'}, &n, ap, rwork), 8.2360679774997898, TOL,
                  "inf lower unit");
    ASSERT_EQ_DBL(zlantp_(&(char){'e'}, &(char){'l'}, &(char){'u'}, &n, ap, rwork), sqrt(38.0), TOL, "fro lower unit");
}

int main(void) {
    srand(42);
    test_quick_return();
    test_upper_nonunit();
    test_lower_unit_case_insensitive();
    print_test_summary("zlantp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
