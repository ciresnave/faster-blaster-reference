/* Additional deterministic tests for claqhp_. */
#include "../test_common.h"

#define FC(re, im) __builtin_complex((float)(re), (float)(im))

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern void claqhp_(char *uplo, int *n, float _Complex *ap, float *s, float *scond, float *amax, char *equed);

static void test_claqhp_upper_subset_nonunit_packed_layout(void) {
    TEST_SUITE("claqhp_ v2");

    TEST_CASE("Upper active subset in a non-unit packed layout scales only the active entries");
    {
        char uplo = 'U';
        int n = 3;
        float _Complex storage[8] = {FC(70.0F, 0.0F), FC(1.0F, 10.0F), FC(-1.0F, 2.0F), FC(2.0F, 20.0F),
                                     FC(0.5F, 1.0F), FC(-2.0F, 3.0F), FC(-3.0F, 30.0F), FC(71.0F, 0.0F)};
        float _Complex *ap = storage + 1;
        float s[3] = {2.0F, 3.0F, 4.0F};
        float scond = 0.05F;
        float amax = 30.0F;
        char equed = '?';

        claqhp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqhp_ scales the upper active subset");
        ASSERT_EQ_FLT(crealf(ap[1]), -6.0F, 1.0e-5F,
                      "claqhp_ scales the first upper packed off-diagonal active entry");
        ASSERT_EQ_FLT(cimagf(ap[3]), 8.0F, 1.0e-5F,
                      "claqhp_ scales the second upper packed off-diagonal active entry");
        ASSERT_EQ_FLT(crealf(ap[5]), -48.0F, 1.0e-5F,
                      "claqhp_ scales the final upper packed diagonal using only the real part");
        ASSERT_EQ_FLT(cimagf(ap[5]), 0.0F, 1.0e-5F,
                      "claqhp_ clears the upper packed diagonal imaginary part");
        ASSERT_EQ_FLT(crealf(storage[0]), 70.0F, 1.0e-5F,
                      "claqhp_ preserves the leading packed sentinel");
        ASSERT_EQ_FLT(crealf(storage[7]), 71.0F, 1.0e-5F,
                      "claqhp_ preserves the trailing packed sentinel");
    }
}

static void test_claqhp_detects_invalid_uplo_nonunit_packed_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit packed layout by using the lower active subset");
    {
        char uplo = 'X';
        int n = 3;
        float _Complex storage[8] = {FC(80.0F, 0.0F), FC(1.0F, 10.0F), FC(-1.0F, 2.0F), FC(0.5F, 1.0F),
                                     FC(2.0F, 20.0F), FC(-2.0F, 3.0F), FC(-3.0F, 30.0F), FC(81.0F, 0.0F)};
        float _Complex *ap = storage + 1;
        float s[3] = {2.0F, 3.0F, 4.0F};
        float scond = 0.05F;
        float amax = 30.0F;
        char equed = '?';

        claqhp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqhp_ treats an invalid uplo selector as the lower packed path");
        ASSERT_EQ_FLT(crealf(ap[1]), -6.0F, 1.0e-5F,
                      "claqhp_ scales the first lower packed off-diagonal active entry");
        ASSERT_EQ_FLT(crealf(ap[4]), -24.0F, 1.0e-5F,
                      "claqhp_ scales the second lower packed off-diagonal active entry");
        ASSERT_EQ_FLT(crealf(ap[5]), -48.0F, 1.0e-5F,
                      "claqhp_ scales the final lower packed diagonal using only the real part");
        ASSERT_EQ_FLT(cimagf(ap[5]), 0.0F, 1.0e-5F,
                      "claqhp_ clears the lower packed diagonal imaginary part");
        ASSERT_EQ_FLT(crealf(storage[0]), 80.0F, 1.0e-5F,
                      "claqhp_ preserves the invalid-uplo leading packed sentinel");
        ASSERT_EQ_FLT(crealf(storage[7]), 81.0F, 1.0e-5F,
                      "claqhp_ preserves the invalid-uplo trailing packed sentinel");
    }
}

static void test_claqhp_lower_subset_nonunit_packed_layout(void) {
    TEST_CASE("Lower active subset in a non-unit packed layout scales only the active entries");
    {
        char uplo = 'l';
        int n = 3;
        float _Complex storage[8] = {FC(80.0F, 0.0F), FC(1.0F, 10.0F), FC(-1.0F, 2.0F), FC(0.5F, 1.0F),
                                     FC(2.0F, 20.0F), FC(-2.0F, 3.0F), FC(-3.0F, 30.0F), FC(81.0F, 0.0F)};
        float _Complex *ap = storage + 1;
        float s[3] = {2.0F, 3.0F, 4.0F};
        float scond = 0.05F;
        float amax = 30.0F;
        char equed = '?';

        claqhp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqhp_ scales the lower active subset");
        ASSERT_EQ_FLT(crealf(ap[1]), -6.0F, 1.0e-5F,
                      "claqhp_ scales the first lower packed off-diagonal active entry");
        ASSERT_EQ_FLT(cimagf(ap[2]), 8.0F, 1.0e-5F,
                      "claqhp_ scales the second lower packed off-diagonal active entry");
        ASSERT_EQ_FLT(crealf(ap[5]), -48.0F, 1.0e-5F,
                      "claqhp_ scales the final lower packed diagonal using only the real part");
        ASSERT_EQ_FLT(crealf(storage[0]), 80.0F, 1.0e-5F,
                      "claqhp_ preserves the valid-lower leading packed sentinel");
        ASSERT_EQ_FLT(crealf(storage[7]), 81.0F, 1.0e-5F,
                      "claqhp_ preserves the valid-lower trailing packed sentinel");
    }
}

static void test_claqhp_no_equilibration_nonunit_packed_layout(void) {
    TEST_CASE("No equilibration in a non-unit packed layout leaves the active subset unchanged");
    {
        char uplo = 'u';
        int n = 3;
        float _Complex storage[8] = {FC(70.0F, 0.0F), FC(1.0F, 10.0F), FC(-1.0F, 2.0F), FC(2.0F, 20.0F),
                                     FC(0.5F, 1.0F), FC(-2.0F, 3.0F), FC(-3.0F, 30.0F), FC(71.0F, 0.0F)};
        float _Complex *ap = storage + 1;
        float s[3] = {2.0F, 3.0F, 4.0F};
        float scond = 0.5F;
        float amax = 30.0F;
        char equed = '?';

        claqhp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "claqhp_ skips equilibration inside the safe range");
        ASSERT_EQ_FLT(cimagf(ap[0]), 10.0F, 1.0e-5F,
                      "claqhp_ preserves the diagonal imaginary part when it skips equilibration");
        ASSERT_EQ_FLT(crealf(ap[1]), -1.0F, 1.0e-5F,
                      "claqhp_ leaves the active upper off-diagonal entry unchanged");
        ASSERT_EQ_FLT(crealf(storage[7]), 71.0F, 1.0e-5F,
                      "claqhp_ preserves the packed sentinel when it skips equilibration");
    }
}

static void test_claqhp_boundary_quick_return_nonunit_packed_layout(void) {
    TEST_CASE("Boundary quick return in a non-unit packed layout leaves the packed storage unchanged");
    {
        char uplo = 'U';
        int n = 0;
        float _Complex storage[4] = {FC(90.0F, 0.0F), FC(9.0F, 3.0F), FC(91.0F, 0.0F), FC(92.0F, 0.0F)};
        float _Complex *ap = storage + 1;
        float s[1] = {2.0F};
        float scond = 0.01F;
        float amax = 9.0F;
        char equed = '?';

        claqhp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "claqhp_ reports no equilibration on a quick return");
        ASSERT_EQ_FLT(crealf(ap[0]), 9.0F, 1.0e-5F,
                      "claqhp_ preserves the boundary real part on quick return");
        ASSERT_EQ_FLT(cimagf(ap[0]), 3.0F, 1.0e-5F,
                      "claqhp_ preserves the boundary imaginary part on quick return");
        ASSERT_EQ_FLT(crealf(storage[3]), 92.0F, 1.0e-5F,
                      "claqhp_ preserves boundary packed padding on quick return");
    }
}

int main(void) {
    test_claqhp_upper_subset_nonunit_packed_layout();
    test_claqhp_detects_invalid_uplo_nonunit_packed_layout();
    test_claqhp_lower_subset_nonunit_packed_layout();
    test_claqhp_no_equilibration_nonunit_packed_layout();
    test_claqhp_boundary_quick_return_nonunit_packed_layout();
    print_test_summary("claqhp_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}