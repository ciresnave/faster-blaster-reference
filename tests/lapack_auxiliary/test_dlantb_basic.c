/* Test for dlantb_ - triangular band matrix norm */
#include "../test_common.h"
#include <math.h>

extern double dlantb_(char *norm, char *uplo, char *diag, int *n, int *k, double *ab, int *ldab, double *work);

#define TOL 1.0e-12

static void test_quick_return(void) {
    TEST_SUITE("dlantb_ quick return");
    char norm = 'M';
    char uplo = 'U';
    char diag = 'N';
    int n = 0;
    int k = 0;
    int ldab = 1;
    double ab[1] = {0.0};
    double work[1] = {0.0};

    TEST_CASE("Empty band matrix returns zero");
    ASSERT_EQ_DBL(dlantb_(&norm, &uplo, &diag, &n, &k, ab, &ldab, work), 0.0, TOL, "quick return");
}

static void test_upper_nonunit(void) {
    TEST_SUITE("dlantb_ upper non-unit");
    char uplo = 'U';
    char diag = 'N';
    int n = 4;
    int k = 1;
    int ldab = 2;
    double ab[8] = {0.0, 2.0, 4.0, 5.0, -2.0, -1.0, 6.0, 3.0};
    double work[4] = {0.0, 0.0, 0.0, 0.0};

    TEST_CASE("Upper band norms");
    ASSERT_EQ_DBL(dlantb_(&(char){'M'}, &uplo, &diag, &n, &k, ab, &ldab, work), 6.0, TOL, "max upper");
    ASSERT_EQ_DBL(dlantb_(&(char){'1'}, &uplo, &diag, &n, &k, ab, &ldab, work), 9.0, TOL, "one upper");
    ASSERT_EQ_DBL(dlantb_(&(char){'I'}, &uplo, &diag, &n, &k, ab, &ldab, work), 7.0, TOL, "inf upper");
    ASSERT_EQ_DBL(dlantb_(&(char){'F'}, &uplo, &diag, &n, &k, ab, &ldab, work), sqrt(95.0), TOL, "fro upper");
}

static void test_lower_unit_case_insensitive(void) {
    TEST_SUITE("dlantb_ lower unit");
    int n = 4;
    int k = 1;
    int ldab = 2;
    double ab[8] = {9.0, 4.0, 8.0, -2.0, 7.0, 6.0, 5.0, 0.0};
    double work[4] = {0.0, 0.0, 0.0, 0.0};

    TEST_CASE("Lowercase flags and unit diagonal");
    ASSERT_EQ_DBL(dlantb_(&(char){'m'}, &(char){'l'}, &(char){'u'}, &n, &k, ab, &ldab, work), 6.0, TOL,
                  "max lower unit");
    ASSERT_EQ_DBL(dlantb_(&(char){'o'}, &(char){'l'}, &(char){'u'}, &n, &k, ab, &ldab, work), 7.0, TOL,
                  "one lower unit");
    ASSERT_EQ_DBL(dlantb_(&(char){'i'}, &(char){'l'}, &(char){'u'}, &n, &k, ab, &ldab, work), 7.0, TOL,
                  "inf lower unit");
    ASSERT_EQ_DBL(dlantb_(&(char){'e'}, &(char){'l'}, &(char){'u'}, &n, &k, ab, &ldab, work), sqrt(60.0), TOL,
                  "fro lower unit");
}

int main(void) {
    srand(42);
    test_quick_return();
    test_upper_nonunit();
    test_lower_unit_case_insensitive();
    print_test_summary("dlantb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
