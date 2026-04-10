/* Test for slantb_ - triangular band matrix norm */
#include "../test_common.h"
#include <math.h>

extern float slantb_(char *norm, char *uplo, char *diag, int *n, int *k, float *ab, int *ldab, float *work);

#define TOL 1.0e-5F

static void test_quick_return(void) {
    TEST_SUITE("slantb_ quick return");
    char norm = 'M';
    char uplo = 'U';
    char diag = 'N';
    int n = 0;
    int k = 0;
    int ldab = 1;
    float ab[1] = {0.0F};
    float work[1] = {0.0F};

    TEST_CASE("Empty band matrix returns zero");
    ASSERT_EQ_FLT(slantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, work), 0.0F, TOL, "quick return");
}

static void test_upper_nonunit(void) {
    TEST_SUITE("slantb_ upper non-unit");
    char uplo = 'U';
    char diag = 'N';
    int n = 4;
    int k = 1;
    int ldab = 2;
    float ab[8] = {0.0F, 2.0F, 4.0F, 5.0F, -2.0F, -1.0F, 6.0F, 3.0F};
    float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

    TEST_CASE("Upper band norms");
    ASSERT_EQ_FLT(slantb_(&(char){'M'}, &uplo, &diag, &n, &k, ab, &ldab, work), 6.0F, TOL, "max upper");
    ASSERT_EQ_FLT(slantb_(&(char){'1'}, &uplo, &diag, &n, &k, ab, &ldab, work), 9.0F, TOL, "one upper");
    ASSERT_EQ_FLT(slantb_(&(char){'I'}, &uplo, &diag, &n, &k, ab, &ldab, work), 7.0F, TOL, "inf upper");
    ASSERT_EQ_FLT(slantb_(&(char){'F'}, &uplo, &diag, &n, &k, ab, &ldab, work), sqrtf(95.0F), TOL, "fro upper");
}

static void test_lower_unit_case_insensitive(void) {
    TEST_SUITE("slantb_ lower unit");
    int n = 4;
    int k = 1;
    int ldab = 2;
    float ab[8] = {9.0F, 4.0F, 8.0F, -2.0F, 7.0F, 6.0F, 5.0F, 0.0F};
    float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

    TEST_CASE("Lowercase flags and unit diagonal");
    ASSERT_EQ_FLT(slantb_(&(char){'m'}, &(char){'l'}, &(char){'u'}, &n, &k, ab, &ldab, work), 6.0F, TOL,
                  "max lower unit");
    ASSERT_EQ_FLT(slantb_(&(char){'o'}, &(char){'l'}, &(char){'u'}, &n, &k, ab, &ldab, work), 7.0F, TOL,
                  "one lower unit");
    ASSERT_EQ_FLT(slantb_(&(char){'i'}, &(char){'l'}, &(char){'u'}, &n, &k, ab, &ldab, work), 7.0F, TOL,
                  "inf lower unit");
    ASSERT_EQ_FLT(slantb_(&(char){'e'}, &(char){'l'}, &(char){'u'}, &n, &k, ab, &ldab, work), sqrtf(60.0F), TOL,
                  "fro lower unit");
}

int main(void) {
    srand(42);
    test_quick_return();
    test_upper_nonunit();
    test_lower_unit_case_insensitive();
    print_test_summary("slantb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
