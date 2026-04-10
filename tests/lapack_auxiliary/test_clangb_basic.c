/* Test for clangb_ - complex general band matrix norm */
#include "../test_common.h"
#include <math.h>

extern float clangb_(char *norm, int *n, int *kl, int *ku, float _Complex *ab, int *ldab, float *rwork);

#define TOL 1.0e-5F

static void test_quick_return(void) {
    TEST_SUITE("clangb_ quick return");
    char norm = 'M';
    int n = 0;
    int kl = 0;
    int ku = 0;
    int ldab = 1;
    float _Complex ab[1] = {0.0F + (0.0F * _Complex_I)};
    float rwork[1] = {0.0F};

    TEST_CASE("Empty band matrix returns zero");
    ASSERT_EQ_FLT(clangb_(&norm, &n, &kl, &ku, ab, &ldab, rwork), 0.0F, TOL, "quick return");
}

static void test_general_band_norms(void) {
    TEST_SUITE("clangb_ general band norms");
    int n = 4;
    int kl = 1;
    int ku = 2;
    int ldab = 4;
    float _Complex ab[16] = {0.0F + (0.0F * _Complex_I),  0.0F + (0.0F * _Complex_I),  8.0F + (6.0F * _Complex_I),
                             7.0F + (24.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),  -2.0F + (0.0F * _Complex_I),
                             0.0F - (3.0F * _Complex_I),  0.0F + (4.0F * _Complex_I),  3.0F + (4.0F * _Complex_I),
                             0.0F + (5.0F * _Complex_I),  5.0F + (12.0F * _Complex_I), 9.0F + (12.0F * _Complex_I),
                             4.0F + (0.0F * _Complex_I),  1.0F + (0.0F * _Complex_I),  -4.0F + (3.0F * _Complex_I),
                             0.0F + (0.0F * _Complex_I)};
    float rwork[4] = {0.0F, 0.0F, 0.0F, 0.0F};

    TEST_CASE("All supported norms on mixed complex band matrix");
    ASSERT_EQ_FLT(clangb_(&(char){'M'}, &n, &kl, &ku, ab, &ldab, rwork), 25.0F, TOL, "max norm");
    ASSERT_EQ_FLT(clangb_(&(char){'1'}, &n, &kl, &ku, ab, &ldab, rwork), 38.0F, TOL, "one norm");
    ASSERT_EQ_FLT(clangb_(&(char){'I'}, &n, &kl, &ku, ab, &ldab, rwork), 37.0F, TOL, "infinity norm");
    ASSERT_EQ_FLT(clangb_(&(char){'e'}, &n, &kl, &ku, ab, &ldab, rwork), sqrtf(1240.0F), TOL, "frobenius norm");
}

int main(void) {
    srand(42);
    test_quick_return();
    test_general_band_norms();
    print_test_summary("clangb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
