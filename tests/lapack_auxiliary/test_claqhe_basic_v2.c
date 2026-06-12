/* Additional deterministic tests for claqhe_. */
#include "../test_common.h"

#define FC(re, im) __builtin_complex((float)(re), (float)(im))

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern void claqhe_(char *uplo, int *n, float _Complex *a, int *lda, float *s, float *scond, float *amax, char *equed);

static void test_claqhe_upper_subset_nonunit_leading_dimension_layout(void) {
    TEST_SUITE("claqhe_ v2");

    TEST_CASE("Upper active subset in a non-unit leading-dimension layout scales only the active entries");
    {
        char uplo = 'U';
        int n = 3;
        int lda = 5;
        float _Complex a[15] = {FC(1.0F, 10.0F), FC(71.0F, 1.0F), FC(72.0F, 2.0F), FC(81.0F, 0.0F), FC(82.0F, 0.0F),
                                FC(-1.0F, 2.0F), FC(2.0F, 20.0F), FC(73.0F, 3.0F), FC(83.0F, 0.0F), FC(84.0F, 0.0F),
                                FC(0.5F, 1.0F), FC(-2.0F, 3.0F), FC(-3.0F, 30.0F), FC(91.0F, 0.0F), FC(92.0F, 0.0F)};
        float s[3] = {2.0F, 3.0F, 4.0F};
        float scond = 0.05F;
        float amax = 30.0F;
        char equed = '?';

        claqhe_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqhe_ scales the upper active subset");
        ASSERT_EQ_FLT(crealf(a[5]), -6.0F, 1.0e-5F,
                      "claqhe_ scales the first upper off-diagonal active entry");
        ASSERT_EQ_FLT(cimagf(a[10]), 8.0F, 1.0e-5F,
                      "claqhe_ scales the second upper off-diagonal active entry");
        ASSERT_EQ_FLT(crealf(a[12]), -48.0F, 1.0e-5F,
                      "claqhe_ scales the final upper diagonal using only the real part");
        ASSERT_EQ_FLT(cimagf(a[12]), 0.0F, 1.0e-5F,
                      "claqhe_ clears the upper diagonal imaginary part");
        ASSERT_EQ_FLT(crealf(a[1]), 71.0F, 1.0e-5F,
                      "claqhe_ leaves ignored upper-layout lower-triangle storage unchanged");
        ASSERT_EQ_FLT(crealf(a[13]), 91.0F, 1.0e-5F,
                      "claqhe_ preserves non-unit leading-dimension padding");
    }
}

static void test_claqhe_detects_invalid_uplo_nonunit_leading_dimension_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit leading-dimension layout by using the lower active subset");
    {
        char uplo = 'X';
        int n = 3;
        int lda = 5;
        float _Complex a[15] = {FC(1.0F, 10.0F), FC(-1.0F, 2.0F), FC(0.5F, 1.0F), FC(81.0F, 0.0F), FC(82.0F, 0.0F),
                                FC(71.0F, 1.0F), FC(2.0F, 20.0F), FC(-2.0F, 3.0F), FC(83.0F, 0.0F), FC(84.0F, 0.0F),
                                FC(72.0F, 2.0F), FC(73.0F, 3.0F), FC(-3.0F, 30.0F), FC(91.0F, 0.0F), FC(92.0F, 0.0F)};
        float s[3] = {2.0F, 3.0F, 4.0F};
        float scond = 0.05F;
        float amax = 30.0F;
        char equed = '?';

        claqhe_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqhe_ treats an invalid uplo selector as the lower path");
        ASSERT_EQ_FLT(crealf(a[1]), -6.0F, 1.0e-5F,
                      "claqhe_ scales the first lower off-diagonal active entry");
        ASSERT_EQ_FLT(crealf(a[7]), -24.0F, 1.0e-5F,
                      "claqhe_ scales the second lower off-diagonal active entry");
        ASSERT_EQ_FLT(crealf(a[12]), -48.0F, 1.0e-5F,
                      "claqhe_ scales the final lower diagonal using only the real part");
        ASSERT_EQ_FLT(cimagf(a[12]), 0.0F, 1.0e-5F,
                      "claqhe_ clears the lower diagonal imaginary part");
        ASSERT_EQ_FLT(crealf(a[5]), 71.0F, 1.0e-5F,
                      "claqhe_ leaves invalid-uplo upper-triangle garbage unchanged");
        ASSERT_EQ_FLT(crealf(a[13]), 91.0F, 1.0e-5F,
                      "claqhe_ preserves invalid-uplo non-unit leading-dimension padding");
    }
}

static void test_claqhe_lower_subset_nonunit_leading_dimension_layout(void) {
    TEST_CASE("Lower active subset in a non-unit leading-dimension layout scales only the active entries");
    {
        char uplo = 'l';
        int n = 3;
        int lda = 5;
        float _Complex a[15] = {FC(1.0F, 10.0F), FC(-1.0F, 2.0F), FC(0.5F, 1.0F), FC(81.0F, 0.0F), FC(82.0F, 0.0F),
                                FC(71.0F, 1.0F), FC(2.0F, 20.0F), FC(-2.0F, 3.0F), FC(83.0F, 0.0F), FC(84.0F, 0.0F),
                                FC(72.0F, 2.0F), FC(73.0F, 3.0F), FC(-3.0F, 30.0F), FC(91.0F, 0.0F), FC(92.0F, 0.0F)};
        float s[3] = {2.0F, 3.0F, 4.0F};
        float scond = 0.05F;
        float amax = 30.0F;
        char equed = '?';

        claqhe_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqhe_ scales the lower active subset");
        ASSERT_EQ_FLT(crealf(a[1]), -6.0F, 1.0e-5F,
                      "claqhe_ scales the first lower off-diagonal active entry");
        ASSERT_EQ_FLT(cimagf(a[2]), 8.0F, 1.0e-5F,
                      "claqhe_ scales the second lower off-diagonal active entry");
        ASSERT_EQ_FLT(crealf(a[12]), -48.0F, 1.0e-5F,
                      "claqhe_ scales the final lower diagonal using only the real part");
        ASSERT_EQ_FLT(crealf(a[5]), 71.0F, 1.0e-5F,
                      "claqhe_ leaves ignored lower-layout upper-triangle storage unchanged");
        ASSERT_EQ_FLT(crealf(a[13]), 91.0F, 1.0e-5F,
                      "claqhe_ preserves lower subset padding");
    }
}

static void test_claqhe_no_equilibration_nonunit_leading_dimension_layout(void) {
    TEST_CASE("No equilibration in a non-unit leading-dimension layout leaves the active subset unchanged");
    {
        char uplo = 'u';
        int n = 3;
        int lda = 5;
        float _Complex a[15] = {FC(1.0F, 10.0F), FC(71.0F, 1.0F), FC(72.0F, 2.0F), FC(81.0F, 0.0F), FC(82.0F, 0.0F),
                                FC(-1.0F, 2.0F), FC(2.0F, 20.0F), FC(73.0F, 3.0F), FC(83.0F, 0.0F), FC(84.0F, 0.0F),
                                FC(0.5F, 1.0F), FC(-2.0F, 3.0F), FC(-3.0F, 30.0F), FC(91.0F, 0.0F), FC(92.0F, 0.0F)};
        float s[3] = {2.0F, 3.0F, 4.0F};
        float scond = 0.5F;
        float amax = 30.0F;
        char equed = '?';

        claqhe_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "claqhe_ skips equilibration inside the safe range");
        ASSERT_EQ_FLT(cimagf(a[0]), 10.0F, 1.0e-5F,
                      "claqhe_ preserves the diagonal imaginary part when it skips equilibration");
        ASSERT_EQ_FLT(crealf(a[5]), -1.0F, 1.0e-5F,
                      "claqhe_ leaves the active upper off-diagonal entry unchanged");
        ASSERT_EQ_FLT(crealf(a[13]), 91.0F, 1.0e-5F,
                      "claqhe_ preserves padding when it skips equilibration");
    }
}

static void test_claqhe_boundary_quick_return_nonunit_leading_dimension_layout(void) {
    TEST_CASE("Boundary quick return in a non-unit leading-dimension layout leaves the matrix unchanged");
    {
        char uplo = 'U';
        int n = 0;
        int lda = 3;
        float _Complex a[3] = {FC(9.0F, 3.0F), FC(91.0F, 0.0F), FC(92.0F, 0.0F)};
        float s[1] = {2.0F};
        float scond = 0.01F;
        float amax = 9.0F;
        char equed = '?';

        claqhe_(&uplo, &n, a, &lda, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "claqhe_ reports no equilibration on a quick return");
        ASSERT_EQ_FLT(crealf(a[0]), 9.0F, 1.0e-5F,
                      "claqhe_ preserves the boundary real part on quick return");
        ASSERT_EQ_FLT(cimagf(a[0]), 3.0F, 1.0e-5F,
                      "claqhe_ preserves the boundary imaginary part on quick return");
        ASSERT_EQ_FLT(crealf(a[2]), 92.0F, 1.0e-5F,
                      "claqhe_ preserves boundary padding on quick return");
    }
}

int main(void) {
    test_claqhe_upper_subset_nonunit_leading_dimension_layout();
    test_claqhe_detects_invalid_uplo_nonunit_leading_dimension_layout();
    test_claqhe_lower_subset_nonunit_leading_dimension_layout();
    test_claqhe_no_equilibration_nonunit_leading_dimension_layout();
    test_claqhe_boundary_quick_return_nonunit_leading_dimension_layout();
    print_test_summary("claqhe_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}