/* Test for slantr_ - triangular matrix norm (single precision) */
#include "../test_common.h"
#include <math.h>

extern float slantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n, const float *a,
                     const int *lda, float *work);

#define TOL 1.0e-5F

static void test_quick_return(void) {
    TEST_SUITE("slantr_ quick return");
    int m = 0;
    int n = 0;
    int lda = 1;
    float a[1] = {42.0F};
    float work[1] = {0.0F};

    TEST_CASE("All norms return zero for empty matrix");
    ASSERT_EQ_FLT(slantr_("M", "U", "N", &m, &n, a, &lda, work), 0.0F, TOL, "M empty");
    ASSERT_EQ_FLT(slantr_("1", "U", "N", &m, &n, a, &lda, work), 0.0F, TOL, "1 empty");
    ASSERT_EQ_FLT(slantr_("I", "U", "N", &m, &n, a, &lda, work), 0.0F, TOL, "I empty");
    ASSERT_EQ_FLT(slantr_("F", "U", "N", &m, &n, a, &lda, work), 0.0F, TOL, "F empty");
}

static void test_upper_nonunit(void) {
    TEST_SUITE("slantr_ upper non-unit");
    int m = 3;
    int n = 3;
    int lda = 3;
    float work[3] = {0.0F, 0.0F, 0.0F};
    float a[9] = {2.0F, 0.0F, 0.0F, -1.0F, 5.0F, 0.0F, 3.0F, -2.0F, 4.0F};

    TEST_CASE("Upper non-unit norms");
    ASSERT_EQ_FLT(slantr_("M", "U", "N", &m, &n, a, &lda, work), 5.0F, TOL, "Max upper");
    ASSERT_EQ_FLT(slantr_("1", "U", "N", &m, &n, a, &lda, work), 9.0F, TOL, "One upper");
    ASSERT_EQ_FLT(slantr_("O", "U", "N", &m, &n, a, &lda, work), 9.0F, TOL, "O upper");
    ASSERT_EQ_FLT(slantr_("I", "U", "N", &m, &n, a, &lda, work), 7.0F, TOL, "Inf upper");
    ASSERT_EQ_FLT(slantr_("F", "U", "N", &m, &n, a, &lda, work), sqrtf(59.0F), TOL, "F upper");
    ASSERT_EQ_FLT(slantr_("E", "U", "N", &m, &n, a, &lda, work), sqrtf(59.0F), TOL, "E upper");
}

static void test_lower_unit(void) {
    TEST_SUITE("slantr_ lower unit");
    int m = 3;
    int n = 3;
    int lda = 3;
    float work[3] = {0.0F, 0.0F, 0.0F};
    float a[9] = {9.0F, -2.0F, 3.0F, 0.0F, 8.0F, -4.0F, 0.0F, 0.0F, 7.0F};

    TEST_CASE("Lower unit diagonal ignores stored diagonal");
    ASSERT_EQ_FLT(slantr_("M", "L", "U", &m, &n, a, &lda, work), 4.0F, TOL, "Max lower unit");
    ASSERT_EQ_FLT(slantr_("1", "L", "U", &m, &n, a, &lda, work), 6.0F, TOL, "One lower unit");
    ASSERT_EQ_FLT(slantr_("I", "L", "U", &m, &n, a, &lda, work), 8.0F, TOL, "Inf lower unit");
    ASSERT_EQ_FLT(slantr_("F", "L", "U", &m, &n, a, &lda, work), sqrtf(32.0F), TOL, "F lower unit");
}

static void test_case_insensitive_and_lda(void) {
    TEST_SUITE("slantr_ case and lda");
    int m = 2;
    int n = 3;
    int lda = 4;
    float work[3] = {0.0F, 0.0F, 0.0F};
    float a[12] = {1.0F, 0.0F, 0.0F, 0.0F, -2.0F, 3.0F, 0.0F, 0.0F, 4.0F, -5.0F, 0.0F, 0.0F};

    TEST_CASE("Lowercase norm/uplo/diag and lda>m");
    ASSERT_EQ_FLT(slantr_("m", "u", "n", &m, &n, a, &lda, work), 5.0F, TOL, "m lower-case");
    ASSERT_EQ_FLT(slantr_("o", "u", "n", &m, &n, a, &lda, work), 9.0F, TOL, "o lower-case");
    ASSERT_EQ_FLT(slantr_("i", "u", "n", &m, &n, a, &lda, work), 8.0F, TOL, "i lower-case");
    ASSERT_EQ_FLT(slantr_("e", "u", "n", &m, &n, a, &lda, work), sqrtf(55.0F), TOL, "e lower-case");
}

int main(void) {
    srand(42);
    test_quick_return();
    test_upper_nonunit();
    test_lower_unit();
    test_case_insensitive_and_lda();
    print_test_summary("slantr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
