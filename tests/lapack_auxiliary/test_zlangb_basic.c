/* Test for zlangb_ - complex general band matrix norm */
#include "../test_common.h"
#include <math.h>

extern double zlangb_(char *norm, int *n, int *kl, int *ku, double _Complex *ab, int *ldab, double *rwork);

#define TOL 1.0e-12

static void test_quick_return(void) {
    TEST_SUITE("zlangb_ quick return");
    char norm = 'M';
    int n = 0;
    int kl = 0;
    int ku = 0;
    int ldab = 1;
    double _Complex ab[1] = {0.0 + (0.0 * _Complex_I)};
    double rwork[1] = {0.0};

    TEST_CASE("Empty band matrix returns zero");
    ASSERT_EQ_DBL(zlangb_(&norm, &n, &kl, &ku, ab, &ldab, rwork), 0.0, TOL, "quick return");
}

static void test_general_band_norms(void) {
    TEST_SUITE("zlangb_ general band norms");
    int n = 4;
    int kl = 1;
    int ku = 2;
    int ldab = 4;
    double _Complex ab[16] = {
        0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),  8.0 + (6.0 * _Complex_I),  7.0 + (24.0 * _Complex_I),
        0.0 + (0.0 * _Complex_I), -2.0 + (0.0 * _Complex_I), 0.0 - (3.0 * _Complex_I),  0.0 + (4.0 * _Complex_I),
        3.0 + (4.0 * _Complex_I), 0.0 + (5.0 * _Complex_I),  5.0 + (12.0 * _Complex_I), 9.0 + (12.0 * _Complex_I),
        4.0 + (0.0 * _Complex_I), 1.0 + (0.0 * _Complex_I),  -4.0 + (3.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};
    double rwork[4] = {0.0, 0.0, 0.0, 0.0};

    TEST_CASE("All supported norms on mixed complex band matrix");
    ASSERT_EQ_DBL(zlangb_(&(char){'M'}, &n, &kl, &ku, ab, &ldab, rwork), 25.0, TOL, "max norm");
    ASSERT_EQ_DBL(zlangb_(&(char){'1'}, &n, &kl, &ku, ab, &ldab, rwork), 38.0, TOL, "one norm");
    ASSERT_EQ_DBL(zlangb_(&(char){'I'}, &n, &kl, &ku, ab, &ldab, rwork), 37.0, TOL, "infinity norm");
    ASSERT_EQ_DBL(zlangb_(&(char){'e'}, &n, &kl, &ku, ab, &ldab, rwork), sqrt(1240.0), TOL, "frobenius norm");
}

int main(void) {
    srand(42);
    test_quick_return();
    test_general_band_norms();
    print_test_summary("zlangb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
