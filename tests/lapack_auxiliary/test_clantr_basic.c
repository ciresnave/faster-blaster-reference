/* Test for clantr_ - triangular matrix norm (complex single precision) */
#include "../test_common.h"
#include <math.h>

extern float clantr_(const char *norm, const char *uplo, const char *diag, const int *m, const int *n,
                     const float _Complex *a, const int *lda, float *work);

#define TOL 1.0e-5F

static void test_quick_return(void) {
    TEST_SUITE("clantr_ quick return");
    int m = 0;
    int n = 0;
    int lda = 1;
    float _Complex a[1] = {0.0F + (0.0F * _Complex_I)};
    float work[1] = {0.0F};

    TEST_CASE("All norms return zero for empty matrix");
    ASSERT_EQ_FLT(clantr_("M", "U", "N", &m, &n, a, &lda, work), 0.0F, TOL, "M empty");
    ASSERT_EQ_FLT(clantr_("1", "U", "N", &m, &n, a, &lda, work), 0.0F, TOL, "1 empty");
    ASSERT_EQ_FLT(clantr_("I", "U", "N", &m, &n, a, &lda, work), 0.0F, TOL, "I empty");
    ASSERT_EQ_FLT(clantr_("F", "U", "N", &m, &n, a, &lda, work), 0.0F, TOL, "F empty");
}

static void test_upper_nonunit(void) {
    TEST_SUITE("clantr_ upper non-unit");
    int m = 3;
    int n = 3;
    int lda = 3;
    float work[3] = {0.0F, 0.0F, 0.0F};
    float _Complex a[9] = {2.0F + (0.0F * _Complex_I),  0.0F + (0.0F * _Complex_I),  0.0F + (0.0F * _Complex_I),
                           -1.0F + (2.0F * _Complex_I), 3.0F - (4.0F * _Complex_I),  0.0F + (0.0F * _Complex_I),
                           1.0F - (1.0F * _Complex_I),  -2.0F + (0.0F * _Complex_I), -6.0F + (8.0F * _Complex_I)};

    TEST_CASE("Upper non-unit norms");
    ASSERT_EQ_FLT(clantr_("M", "U", "N", &m, &n, a, &lda, work), 10.0F, TOL, "Max upper");
    ASSERT_EQ_FLT(clantr_("1", "U", "N", &m, &n, a, &lda, work), 13.41421356F, 5.0e-5F, "One upper");
    ASSERT_EQ_FLT(clantr_("O", "U", "N", &m, &n, a, &lda, work), 13.41421356F, 5.0e-5F, "O upper");
    ASSERT_EQ_FLT(clantr_("I", "U", "N", &m, &n, a, &lda, work), 10.0F, TOL, "Inf upper");
    ASSERT_EQ_FLT(clantr_("F", "U", "N", &m, &n, a, &lda, work), sqrtf(140.0F), TOL, "F upper");
    ASSERT_EQ_FLT(clantr_("E", "U", "N", &m, &n, a, &lda, work), sqrtf(140.0F), TOL, "E upper");
}

static void test_lower_unit(void) {
    TEST_SUITE("clantr_ lower unit");
    int m = 3;
    int n = 3;
    int lda = 3;
    float work[3] = {0.0F, 0.0F, 0.0F};
    float _Complex a[9] = {9.0F + (9.0F * _Complex_I), 1.0F + (2.0F * _Complex_I), -3.0F + (4.0F * _Complex_I),
                           0.0F + (0.0F * _Complex_I), 8.0F - (8.0F * _Complex_I), 2.0F - (1.0F * _Complex_I),
                           0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 7.0F + (1.0F * _Complex_I)};

    TEST_CASE("Lower unit diagonal ignores stored diagonal");
    ASSERT_EQ_FLT(clantr_("M", "L", "U", &m, &n, a, &lda, work), 5.0F, TOL, "Max lower unit");
    ASSERT_EQ_FLT(clantr_("1", "L", "U", &m, &n, a, &lda, work), 8.23606798F, 5.0e-5F, "One lower unit");
    ASSERT_EQ_FLT(clantr_("I", "L", "U", &m, &n, a, &lda, work), 8.23606798F, 5.0e-5F, "Inf lower unit");
    ASSERT_EQ_FLT(clantr_("F", "L", "U", &m, &n, a, &lda, work), sqrtf(38.0F), TOL, "F lower unit");
}

static void test_case_insensitive_and_lda(void) {
    TEST_SUITE("clantr_ case and lda");
    int m = 2;
    int n = 3;
    int lda = 4;
    float work[3] = {0.0F, 0.0F, 0.0F};
    float _Complex a[12] = {1.0F + (1.0F * _Complex_I),   0.0F + (0.0F * _Complex_I),  0.0F + (0.0F * _Complex_I),
                            0.0F + (0.0F * _Complex_I),   -2.0F + (0.0F * _Complex_I), 3.0F + (4.0F * _Complex_I),
                            0.0F + (0.0F * _Complex_I),   0.0F + (0.0F * _Complex_I),  4.0F - (3.0F * _Complex_I),
                            -5.0F + (12.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),  0.0F + (0.0F * _Complex_I)};

    TEST_CASE("Lowercase norm/uplo/diag and lda>m");
    ASSERT_EQ_FLT(clantr_("m", "u", "n", &m, &n, a, &lda, work), 13.0F, TOL, "m lower-case");
    ASSERT_EQ_FLT(clantr_("o", "u", "n", &m, &n, a, &lda, work), 18.0F, TOL, "o lower-case");
    ASSERT_EQ_FLT(clantr_("i", "u", "n", &m, &n, a, &lda, work), 18.0F, TOL, "i lower-case");
    ASSERT_EQ_FLT(clantr_("e", "u", "n", &m, &n, a, &lda, work), 15.0F, TOL, "e lower-case");
}

int main(void) {
    srand(42);
    test_quick_return();
    test_upper_nonunit();
    test_lower_unit();
    test_case_insensitive_and_lda();
    print_test_summary("clantr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
