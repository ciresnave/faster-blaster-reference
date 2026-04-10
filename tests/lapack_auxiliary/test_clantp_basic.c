/* Test for clantp_ - complex triangular packed matrix norm */
#include "../test_common.h"
#include <math.h>

extern float clantp_(char *norm, char *uplo, char *diag, int *n, float _Complex *ap, float *rwork);

#define TOL 1.0e-5F

static void test_quick_return(void) {
    TEST_SUITE("clantp_ quick return");
    char norm = 'M';
    char uplo = 'U';
    char diag = 'N';
    int n = 0;
    float _Complex ap[1] = {0.0F + (0.0F * _Complex_I)};
    float rwork[1] = {0.0F};

    TEST_CASE("Empty packed matrix returns zero");
    ASSERT_EQ_FLT(clantp_(&norm, &uplo, &diag, &n, ap, rwork), 0.0F, TOL, "quick return");
}

static void test_upper_nonunit(void) {
    TEST_SUITE("clantp_ upper non-unit");
    int n = 3;
    float _Complex ap[6] = {2.0F + (0.0F * _Complex_I),  1.0F + (2.0F * _Complex_I), 3.0F - (4.0F * _Complex_I),
                            -2.0F + (0.0F * _Complex_I), 1.0F - (1.0F * _Complex_I), -8.0F + (6.0F * _Complex_I)};
    float rwork[3] = {0.0F, 0.0F, 0.0F};

    TEST_CASE("Upper packed norms");
    ASSERT_EQ_FLT(clantp_(&(char){'M'}, &(char){'U'}, &(char){'N'}, &n, ap, rwork), 10.0F, TOL, "max upper");
    ASSERT_EQ_FLT(clantp_(&(char){'1'}, &(char){'U'}, &(char){'N'}, &n, ap, rwork), 13.41421356F, 5.0e-5F, "one upper");
    ASSERT_EQ_FLT(clantp_(&(char){'I'}, &(char){'U'}, &(char){'N'}, &n, ap, rwork), 10.0F, TOL, "inf upper");
    ASSERT_EQ_FLT(clantp_(&(char){'F'}, &(char){'U'}, &(char){'N'}, &n, ap, rwork), sqrtf(140.0F), TOL, "fro upper");
}

static void test_lower_unit_case_insensitive(void) {
    TEST_SUITE("clantp_ lower unit");
    int n = 3;
    float _Complex ap[6] = {9.0F + (9.0F * _Complex_I), 1.0F + (2.0F * _Complex_I), -3.0F + (4.0F * _Complex_I),
                            8.0F - (8.0F * _Complex_I), 2.0F - (1.0F * _Complex_I), 7.0F + (1.0F * _Complex_I)};
    float rwork[3] = {0.0F, 0.0F, 0.0F};

    TEST_CASE("Lowercase flags and unit diagonal");
    ASSERT_EQ_FLT(clantp_(&(char){'m'}, &(char){'l'}, &(char){'u'}, &n, ap, rwork), 5.0F, TOL, "max lower unit");
    ASSERT_EQ_FLT(clantp_(&(char){'o'}, &(char){'l'}, &(char){'u'}, &n, ap, rwork), 8.23606798F, 5.0e-5F,
                  "one lower unit");
    ASSERT_EQ_FLT(clantp_(&(char){'i'}, &(char){'l'}, &(char){'u'}, &n, ap, rwork), 8.23606798F, 5.0e-5F,
                  "inf lower unit");
    ASSERT_EQ_FLT(clantp_(&(char){'e'}, &(char){'l'}, &(char){'u'}, &n, ap, rwork), sqrtf(38.0F), TOL,
                  "fro lower unit");
}

int main(void) {
    srand(42);
    test_quick_return();
    test_upper_nonunit();
    test_lower_unit_case_insensitive();
    print_test_summary("clantp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
