/* Test for slantp_ - triangular packed matrix norm */
#include "../test_common.h"
#include <math.h>

extern float slantp_(char *norm, char *uplo, char *diag, int *n, float *ap, float *work);

#define TOL 1.0e-5F

static void test_quick_return(void) {
    TEST_SUITE("slantp_ quick return");
    char norm = 'M';
    char uplo = 'U';
    char diag = 'N';
    int n = 0;
    float ap[1] = {0.0F};
    float work[1] = {0.0F};

    TEST_CASE("Empty packed matrix returns zero");
    ASSERT_EQ_FLT(slantp_(&norm, &uplo, &diag, &n, ap, work), 0.0F, TOL, "quick return");
}

static void test_upper_nonunit(void) {
    TEST_SUITE("slantp_ upper non-unit");
    int n = 3;
    float ap[6] = {2.0F, -3.0F, 5.0F, 4.0F, -1.0F, 6.0F};
    float work[3] = {0.0F, 0.0F, 0.0F};

    TEST_CASE("Upper packed norms");
    ASSERT_EQ_FLT(slantp_(&(char){'M'}, &(char){'U'}, &(char){'N'}, &n, ap, work), 6.0F, TOL, "max upper");
    ASSERT_EQ_FLT(slantp_(&(char){'1'}, &(char){'U'}, &(char){'N'}, &n, ap, work), 11.0F, TOL, "one upper");
    ASSERT_EQ_FLT(slantp_(&(char){'I'}, &(char){'U'}, &(char){'N'}, &n, ap, work), 9.0F, TOL, "inf upper");
    ASSERT_EQ_FLT(slantp_(&(char){'F'}, &(char){'U'}, &(char){'N'}, &n, ap, work), sqrtf(91.0F), TOL, "fro upper");
}

static void test_lower_unit_case_insensitive(void) {
    TEST_SUITE("slantp_ lower unit");
    int n = 3;
    float ap[6] = {9.0F, -2.0F, 4.0F, 8.0F, -3.0F, 7.0F};
    float work[3] = {0.0F, 0.0F, 0.0F};

    TEST_CASE("Lowercase flags and unit diagonal");
    ASSERT_EQ_FLT(slantp_(&(char){'m'}, &(char){'l'}, &(char){'u'}, &n, ap, work), 4.0F, TOL, "max lower unit");
    ASSERT_EQ_FLT(slantp_(&(char){'o'}, &(char){'l'}, &(char){'u'}, &n, ap, work), 7.0F, TOL, "one lower unit");
    ASSERT_EQ_FLT(slantp_(&(char){'i'}, &(char){'l'}, &(char){'u'}, &n, ap, work), 8.0F, TOL, "inf lower unit");
    ASSERT_EQ_FLT(slantp_(&(char){'e'}, &(char){'l'}, &(char){'u'}, &n, ap, work), sqrtf(32.0F), TOL, "fro lower unit");
}

int main(void) {
    srand(42);
    test_quick_return();
    test_upper_nonunit();
    test_lower_unit_case_insensitive();
    print_test_summary("slantp_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
