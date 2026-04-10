/* Test for dlangb_ - general band matrix norm */
#include "../test_common.h"
#include <math.h>

extern double dlangb_(char *norm, int *n, int *kl, int *ku, double *ab, int *ldab, double *work);

#define TOL 1.0e-12

static void test_quick_return(void) {
    TEST_SUITE("dlangb_ quick return");
    char norm = 'M';
    int n = 0;
    int kl = 0;
    int ku = 0;
    int ldab = 1;
    double ab[1] = {0.0};
    double work[1] = {0.0};

    TEST_CASE("Empty band matrix returns zero");
    ASSERT_EQ_DBL(dlangb_(&norm, &n, &kl, &ku, ab, &ldab, work), 0.0, TOL, "quick return");
}

static void test_general_band_norms(void) {
    TEST_SUITE("dlangb_ general band norms");
    int n = 4;
    int kl = 1;
    int ku = 2;
    int ldab = 4;
    double ab[16] = {0.0, 0.0, 3.0, 8.0, 0.0, -2.0, -6.0, -4.0, 1.0, 5.0, 7.0, 9.0, 4.0, -1.0, 2.0, 0.0};
    double work[4] = {0.0, 0.0, 0.0, 0.0};

    TEST_CASE("All supported norms on mixed band matrix");
    ASSERT_EQ_DBL(dlangb_(&(char){'M'}, &n, &kl, &ku, ab, &ldab, work), 9.0, TOL, "max norm");
    ASSERT_EQ_DBL(dlangb_(&(char){'1'}, &n, &kl, &ku, ab, &ldab, work), 22.0, TOL, "one norm");
    ASSERT_EQ_DBL(dlangb_(&(char){'I'}, &n, &kl, &ku, ab, &ldab, work), 23.0, TOL, "infinity norm");
    ASSERT_EQ_DBL(dlangb_(&(char){'e'}, &n, &kl, &ku, ab, &ldab, work), sqrt(306.0), TOL, "frobenius norm");
}

int main(void) {
    srand(42);
    test_quick_return();
    test_general_band_norms();
    print_test_summary("dlangb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
