/* Test for slangb_ - general band matrix norm */
#include "../test_common.h"
#include <math.h>

extern float slangb_(char *norm, int *n, int *kl, int *ku, float *ab, int *ldab, float *work);

#define TOL 1.0e-5F

static void test_quick_return(void) {
    TEST_SUITE("slangb_ quick return");
    char norm = 'M';
    int n = 0;
    int kl = 0;
    int ku = 0;
    int ldab = 1;
    float ab[1] = {0.0F};
    float work[1] = {0.0F};

    TEST_CASE("Empty band matrix returns zero");
    ASSERT_EQ_FLT(slangb_(&norm, &n, &kl, &ku, ab, &ldab, work), 0.0F, TOL, "quick return");
}

static void test_general_band_norms(void) {
    TEST_SUITE("slangb_ general band norms");
    int n = 4;
    int kl = 1;
    int ku = 2;
    int ldab = 4;
    float ab[16] = {0.0F, 0.0F, 3.0F, 8.0F, 0.0F, -2.0F, -6.0F, -4.0F, 1.0F, 5.0F, 7.0F, 9.0F, 4.0F, -1.0F, 2.0F, 0.0F};
    float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

    TEST_CASE("All supported norms on mixed band matrix");
    ASSERT_EQ_FLT(slangb_(&(char){'M'}, &n, &kl, &ku, ab, &ldab, work), 9.0F, TOL, "max norm");
    ASSERT_EQ_FLT(slangb_(&(char){'1'}, &n, &kl, &ku, ab, &ldab, work), 22.0F, TOL, "one norm");
    ASSERT_EQ_FLT(slangb_(&(char){'I'}, &n, &kl, &ku, ab, &ldab, work), 23.0F, TOL, "infinity norm");
    ASSERT_EQ_FLT(slangb_(&(char){'e'}, &n, &kl, &ku, ab, &ldab, work), sqrtf(306.0F), TOL, "frobenius norm");
}

int main(void) {
    srand(42);
    test_quick_return();
    test_general_band_norms();
    print_test_summary("slangb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
