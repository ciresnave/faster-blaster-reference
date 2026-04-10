/* Test for clantb_ - complex triangular band matrix norm */
#include "../test_common.h"
#include <math.h>

extern float clantb_(char *norm, char *uplo, char *diag, int *n, int *k, float _Complex *ab, int *ldab, float *rwork);

#define TOL 1.0e-5F

static void test_quick_return(void) {
    TEST_SUITE("clantb_ quick return");
    char norm = 'M';
    char uplo = 'U';
    char diag = 'N';
    int n = 0;
    int k = 0;
    int ldab = 1;
    float _Complex ab[1] = {0.0F + (0.0F * _Complex_I)};
    float rwork[1] = {0.0F};

    TEST_CASE("Empty band matrix returns zero");
    ASSERT_EQ_FLT(clantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, rwork), 0.0F, TOL, "quick return");
}

static void test_upper_nonunit(void) {
    TEST_SUITE("clantb_ upper non-unit");
    int n = 4;
    int k = 1;
    int ldab = 2;
    float _Complex ab[8] = {0.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I),  1.0F + (2.0F * _Complex_I),
                            3.0F - (4.0F * _Complex_I), -2.0F + (0.0F * _Complex_I), -1.0F + (0.0F * _Complex_I),
                            4.0F - (3.0F * _Complex_I), -8.0F + (6.0F * _Complex_I)};
    float rwork[4] = {0.0F, 0.0F, 0.0F, 0.0F};

    TEST_CASE("Upper band norms");
    ASSERT_EQ_FLT(clantb_(&(char){'M'}, &(char){'U'}, &(char){'N'}, &n, &k, ab, &ldab, rwork), 10.0F, TOL, "max upper");
    ASSERT_EQ_FLT(clantb_(&(char){'1'}, &(char){'U'}, &(char){'N'}, &n, &k, ab, &ldab, rwork), 15.0F, TOL, "one upper");
    ASSERT_EQ_FLT(clantb_(&(char){'I'}, &(char){'U'}, &(char){'N'}, &n, &k, ab, &ldab, rwork), 10.0F, TOL, "inf upper");
    ASSERT_EQ_FLT(clantb_(&(char){'F'}, &(char){'U'}, &(char){'N'}, &n, &k, ab, &ldab, rwork), sqrtf(164.0F), TOL,
                  "fro upper");
}

static void test_lower_unit_case_insensitive(void) {
    TEST_SUITE("clantb_ lower unit");
    int n = 4;
    int k = 1;
    int ldab = 2;
    float _Complex ab[8] = {9.0F + (9.0F * _Complex_I),  1.0F + (2.0F * _Complex_I), 8.0F - (8.0F * _Complex_I),
                            -3.0F + (4.0F * _Complex_I), 7.0F + (1.0F * _Complex_I), 2.0F - (1.0F * _Complex_I),
                            5.0F + (0.0F * _Complex_I),  0.0F + (0.0F * _Complex_I)};
    float rwork[4] = {0.0F, 0.0F, 0.0F, 0.0F};

    TEST_CASE("Lowercase flags and unit diagonal");
    ASSERT_EQ_FLT(clantb_(&(char){'m'}, &(char){'l'}, &(char){'u'}, &n, &k, ab, &ldab, rwork), 5.0F, TOL,
                  "max lower unit");
    ASSERT_EQ_FLT(clantb_(&(char){'o'}, &(char){'l'}, &(char){'u'}, &n, &k, ab, &ldab, rwork), 6.0F, TOL,
                  "one lower unit");
    ASSERT_EQ_FLT(clantb_(&(char){'i'}, &(char){'l'}, &(char){'u'}, &n, &k, ab, &ldab, rwork), 6.0F, TOL,
                  "inf lower unit");
    ASSERT_EQ_FLT(clantb_(&(char){'e'}, &(char){'l'}, &(char){'u'}, &n, &k, ab, &ldab, rwork), sqrtf(39.0F), TOL,
                  "fro lower unit");
}

int main(void) {
    srand(42);
    test_quick_return();
    test_upper_nonunit();
    test_lower_unit_case_insensitive();
    print_test_summary("clantb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
