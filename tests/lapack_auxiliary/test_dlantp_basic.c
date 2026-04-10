/* Test for dlantp_ - triangular packed matrix norm */
#include "../test_common.h"
#include <math.h>

extern double dlantp_(char *norm, char *uplo, char *diag, int *n, double *ap, double *work);

#define TOL 1.0e-12

static void test_quick_return(void) {
    TEST_SUITE("dlantp_ quick return");
    char norm = 'M';
    char uplo = 'U';
    char diag = 'N';
    int n = 0;
    double ap[1] = {0.0};
    double work[1] = {0.0};

    TEST_CASE("Empty packed matrix returns zero");
    ASSERT_EQ_DBL(dlantp_(&norm, &uplo, &diag, &n, ap, work), 0.0, TOL, "quick return");
}

static void test_upper_nonunit(void) {
    TEST_SUITE("dlantp_ upper non-unit");
    int n = 3;
    double ap[6] = {2.0, -3.0, 5.0, 4.0, -1.0, 6.0};
    double work[3] = {0.0, 0.0, 0.0};

    TEST_CASE("Upper packed norms");
    ASSERT_EQ_DBL(dlantp_(&(char){'M'}, &(char){'U'}, &(char){'N'}, &n, ap, work), 6.0, TOL, "max upper");
    ASSERT_EQ_DBL(dlantp_(&(char){'1'}, &(char){'U'}, &(char){'N'}, &n, ap, work), 11.0, TOL, "one upper");
    ASSERT_EQ_DBL(dlantp_(&(char){'I'}, &(char){'U'}, &(char){'N'}, &n, ap, work), 9.0, TOL, "inf upper");
    ASSERT_EQ_DBL(dlantp_(&(char){'F'}, &(char){'U'}, &(char){'N'}, &n, ap, work), sqrt(91.0), TOL, "fro upper");
}

static void test_lower_unit_case_insensitive(void) {
    TEST_SUITE("dlantp_ lower unit");
    int n = 3;
    double ap[6] = {9.0, -2.0, 4.0, 8.0, -3.0, 7.0};
    double work[3] = {0.0, 0.0, 0.0};

    TEST_CASE("Lowercase flags and unit diagonal");
    ASSERT_EQ_DBL(dlantp_(&(char){'m'}, &(char){'l'}, &(char){'u'}, &n, ap, work), 4.0, TOL, "max lower unit");
    ASSERT_EQ_DBL(dlantp_(&(char){'o'}, &(char){'l'}, &(char){'u'}, &n, ap, work), 7.0, TOL, "one lower unit");
    ASSERT_EQ_DBL(dlantp_(&(char){'i'}, &(char){'l'}, &(char){'u'}, &n, ap, work), 8.0, TOL, "inf lower unit");
    ASSERT_EQ_DBL(dlantp_(&(char){'e'}, &(char){'l'}, &(char){'u'}, &n, ap, work), sqrt(32.0), TOL, "fro lower unit");
}

int main(void) {
    srand(42);
    test_quick_return();
    test_upper_nonunit();
    test_lower_unit_case_insensitive();
    print_test_summary("dlantp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
