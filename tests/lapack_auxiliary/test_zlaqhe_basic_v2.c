/* Additional deterministic tests for zlaqhe_. */
#include "../test_common.h"

#define ZC(re, im) __builtin_complex((double)(re), (double)(im))

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern void zlaqhe_(char *uplo, int *n, double _Complex *a, int *lda, double *s, double *scond, double *amax,
                    char *equed);

static void test_zlaqhe_upper_subset_nonunit_leading_dimension_layout(void) {
    TEST_SUITE("zlaqhe_ v2");

    TEST_CASE("Upper active subset in a non-unit leading-dimension layout scales only the active entries");
    {
        char uplo = 'U';
        int n = 3;
        int lda = 5;
        double _Complex a[15] = {ZC(1.0, 10.0), ZC(71.0, 1.0), ZC(72.0, 2.0), ZC(81.0, 0.0), ZC(82.0, 0.0),
                                 ZC(-1.0, 2.0), ZC(2.0, 20.0), ZC(73.0, 3.0), ZC(83.0, 0.0), ZC(84.0, 0.0),
                                 ZC(0.5, 1.0), ZC(-2.0, 3.0), ZC(-3.0, 30.0), ZC(91.0, 0.0), ZC(92.0, 0.0)};
        double s[3] = {2.0, 3.0, 4.0};
        double scond = 0.05;
        double amax = 30.0;
        char equed = '?';

        zlaqhe_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqhe_ scales the upper active subset");
        ASSERT_EQ_DBL(creal(a[5]), -6.0, 1.0e-12,
                      "zlaqhe_ scales the first upper off-diagonal active entry");
        ASSERT_EQ_DBL(cimag(a[10]), 8.0, 1.0e-12,
                      "zlaqhe_ scales the second upper off-diagonal active entry");
        ASSERT_EQ_DBL(creal(a[12]), -48.0, 1.0e-12,
                      "zlaqhe_ scales the final upper diagonal using only the real part");
        ASSERT_EQ_DBL(cimag(a[12]), 0.0, 1.0e-12,
                      "zlaqhe_ clears the upper diagonal imaginary part");
        ASSERT_EQ_DBL(creal(a[1]), 71.0, 1.0e-12,
                      "zlaqhe_ leaves ignored upper-layout lower-triangle storage unchanged");
        ASSERT_EQ_DBL(creal(a[13]), 91.0, 1.0e-12,
                      "zlaqhe_ preserves non-unit leading-dimension padding");
    }
}

static void test_zlaqhe_detects_invalid_uplo_nonunit_leading_dimension_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit leading-dimension layout by using the lower active subset");
    {
        char uplo = 'X';
        int n = 3;
        int lda = 5;
        double _Complex a[15] = {ZC(1.0, 10.0), ZC(-1.0, 2.0), ZC(0.5, 1.0), ZC(81.0, 0.0), ZC(82.0, 0.0),
                                 ZC(71.0, 1.0), ZC(2.0, 20.0), ZC(-2.0, 3.0), ZC(83.0, 0.0), ZC(84.0, 0.0),
                                 ZC(72.0, 2.0), ZC(73.0, 3.0), ZC(-3.0, 30.0), ZC(91.0, 0.0), ZC(92.0, 0.0)};
        double s[3] = {2.0, 3.0, 4.0};
        double scond = 0.05;
        double amax = 30.0;
        char equed = '?';

        zlaqhe_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqhe_ treats an invalid uplo selector as the lower path");
        ASSERT_EQ_DBL(creal(a[1]), -6.0, 1.0e-12,
                      "zlaqhe_ scales the first lower off-diagonal active entry");
        ASSERT_EQ_DBL(creal(a[7]), -24.0, 1.0e-12,
                      "zlaqhe_ scales the second lower off-diagonal active entry");
        ASSERT_EQ_DBL(creal(a[12]), -48.0, 1.0e-12,
                      "zlaqhe_ scales the final lower diagonal using only the real part");
        ASSERT_EQ_DBL(cimag(a[12]), 0.0, 1.0e-12,
                      "zlaqhe_ clears the lower diagonal imaginary part");
        ASSERT_EQ_DBL(creal(a[5]), 71.0, 1.0e-12,
                      "zlaqhe_ leaves invalid-uplo upper-triangle garbage unchanged");
        ASSERT_EQ_DBL(creal(a[13]), 91.0, 1.0e-12,
                      "zlaqhe_ preserves invalid-uplo non-unit leading-dimension padding");
    }
}

static void test_zlaqhe_lower_subset_nonunit_leading_dimension_layout(void) {
    TEST_CASE("Lower active subset in a non-unit leading-dimension layout scales only the active entries");
    {
        char uplo = 'l';
        int n = 3;
        int lda = 5;
        double _Complex a[15] = {ZC(1.0, 10.0), ZC(-1.0, 2.0), ZC(0.5, 1.0), ZC(81.0, 0.0), ZC(82.0, 0.0),
                                 ZC(71.0, 1.0), ZC(2.0, 20.0), ZC(-2.0, 3.0), ZC(83.0, 0.0), ZC(84.0, 0.0),
                                 ZC(72.0, 2.0), ZC(73.0, 3.0), ZC(-3.0, 30.0), ZC(91.0, 0.0), ZC(92.0, 0.0)};
        double s[3] = {2.0, 3.0, 4.0};
        double scond = 0.05;
        double amax = 30.0;
        char equed = '?';

        zlaqhe_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqhe_ scales the lower active subset");
        ASSERT_EQ_DBL(creal(a[1]), -6.0, 1.0e-12,
                      "zlaqhe_ scales the first lower off-diagonal active entry");
        ASSERT_EQ_DBL(cimag(a[2]), 8.0, 1.0e-12,
                      "zlaqhe_ scales the second lower off-diagonal active entry");
        ASSERT_EQ_DBL(creal(a[12]), -48.0, 1.0e-12,
                      "zlaqhe_ scales the final lower diagonal using only the real part");
        ASSERT_EQ_DBL(creal(a[5]), 71.0, 1.0e-12,
                      "zlaqhe_ leaves ignored lower-layout upper-triangle storage unchanged");
        ASSERT_EQ_DBL(creal(a[13]), 91.0, 1.0e-12,
                      "zlaqhe_ preserves lower subset padding");
    }
}

static void test_zlaqhe_no_equilibration_nonunit_leading_dimension_layout(void) {
    TEST_CASE("No equilibration in a non-unit leading-dimension layout leaves the active subset unchanged");
    {
        char uplo = 'u';
        int n = 3;
        int lda = 5;
        double _Complex a[15] = {ZC(1.0, 10.0), ZC(71.0, 1.0), ZC(72.0, 2.0), ZC(81.0, 0.0), ZC(82.0, 0.0),
                                 ZC(-1.0, 2.0), ZC(2.0, 20.0), ZC(73.0, 3.0), ZC(83.0, 0.0), ZC(84.0, 0.0),
                                 ZC(0.5, 1.0), ZC(-2.0, 3.0), ZC(-3.0, 30.0), ZC(91.0, 0.0), ZC(92.0, 0.0)};
        double s[3] = {2.0, 3.0, 4.0};
        double scond = 0.5;
        double amax = 30.0;
        char equed = '?';

        zlaqhe_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "zlaqhe_ skips equilibration inside the safe range");
        ASSERT_EQ_DBL(cimag(a[0]), 10.0, 1.0e-12,
                      "zlaqhe_ preserves the diagonal imaginary part when it skips equilibration");
        ASSERT_EQ_DBL(creal(a[5]), -1.0, 1.0e-12,
                      "zlaqhe_ leaves the active upper off-diagonal entry unchanged");
        ASSERT_EQ_DBL(creal(a[13]), 91.0, 1.0e-12,
                      "zlaqhe_ preserves padding when it skips equilibration");
    }
}

static void test_zlaqhe_boundary_quick_return_nonunit_leading_dimension_layout(void) {
    TEST_CASE("Boundary quick return in a non-unit leading-dimension layout leaves the matrix unchanged");
    {
        char uplo = 'U';
        int n = 0;
        int lda = 3;
        double _Complex a[3] = {ZC(9.0, 3.0), ZC(91.0, 0.0), ZC(92.0, 0.0)};
        double s[1] = {2.0};
        double scond = 0.01;
        double amax = 9.0;
        char equed = '?';

        zlaqhe_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "zlaqhe_ reports no equilibration on a quick return");
        ASSERT_EQ_DBL(creal(a[0]), 9.0, 1.0e-12,
                      "zlaqhe_ preserves the boundary real part on quick return");
        ASSERT_EQ_DBL(cimag(a[0]), 3.0, 1.0e-12,
                      "zlaqhe_ preserves the boundary imaginary part on quick return");
        ASSERT_EQ_DBL(creal(a[2]), 92.0, 1.0e-12,
                      "zlaqhe_ preserves boundary padding on quick return");
    }
}

int main(void) {
    test_zlaqhe_upper_subset_nonunit_leading_dimension_layout();
    test_zlaqhe_detects_invalid_uplo_nonunit_leading_dimension_layout();
    test_zlaqhe_lower_subset_nonunit_leading_dimension_layout();
    test_zlaqhe_no_equilibration_nonunit_leading_dimension_layout();
    test_zlaqhe_boundary_quick_return_nonunit_leading_dimension_layout();
    print_test_summary("zlaqhe_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}