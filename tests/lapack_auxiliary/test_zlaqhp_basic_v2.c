/* Additional deterministic tests for zlaqhp_. */
#include "../test_common.h"

#define ZC(re, im) __builtin_complex((double)(re), (double)(im))

/* NOLINTNEXTLINE(readability-identifier-naming) */
extern void zlaqhp_(char *uplo, int *n, double _Complex *ap, double *s, double *scond, double *amax, char *equed);

static void test_zlaqhp_upper_subset_nonunit_packed_layout(void) {
    TEST_SUITE("zlaqhp_ v2");

    TEST_CASE("Upper active subset in a non-unit packed layout scales only the active entries");
    {
        char uplo = 'U';
        int n = 3;
        double _Complex storage[8] = {ZC(70.0, 0.0), ZC(1.0, 10.0), ZC(-1.0, 2.0), ZC(2.0, 20.0),
                                      ZC(0.5, 1.0), ZC(-2.0, 3.0), ZC(-3.0, 30.0), ZC(71.0, 0.0)};
        double _Complex *ap = storage + 1;
        double s[3] = {2.0, 3.0, 4.0};
        double scond = 0.05;
        double amax = 30.0;
        char equed = '?';

        zlaqhp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqhp_ scales the upper active subset");
        ASSERT_EQ_DBL(creal(ap[1]), -6.0, 1.0e-12,
                      "zlaqhp_ scales the first upper packed off-diagonal active entry");
        ASSERT_EQ_DBL(cimag(ap[3]), 8.0, 1.0e-12,
                      "zlaqhp_ scales the second upper packed off-diagonal active entry");
        ASSERT_EQ_DBL(creal(ap[5]), -48.0, 1.0e-12,
                      "zlaqhp_ scales the final upper packed diagonal using only the real part");
        ASSERT_EQ_DBL(cimag(ap[5]), 0.0, 1.0e-12,
                      "zlaqhp_ clears the upper packed diagonal imaginary part");
        ASSERT_EQ_DBL(creal(storage[0]), 70.0, 1.0e-12,
                      "zlaqhp_ preserves the leading packed sentinel");
        ASSERT_EQ_DBL(creal(storage[7]), 71.0, 1.0e-12,
                      "zlaqhp_ preserves the trailing packed sentinel");
    }
}

static void test_zlaqhp_detects_invalid_uplo_nonunit_packed_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit packed layout by using the lower active subset");
    {
        char uplo = 'X';
        int n = 3;
        double _Complex storage[8] = {ZC(80.0, 0.0), ZC(1.0, 10.0), ZC(-1.0, 2.0), ZC(0.5, 1.0),
                                      ZC(2.0, 20.0), ZC(-2.0, 3.0), ZC(-3.0, 30.0), ZC(81.0, 0.0)};
        double _Complex *ap = storage + 1;
        double s[3] = {2.0, 3.0, 4.0};
        double scond = 0.05;
        double amax = 30.0;
        char equed = '?';

        zlaqhp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqhp_ treats an invalid uplo selector as the lower packed path");
        ASSERT_EQ_DBL(creal(ap[1]), -6.0, 1.0e-12,
                      "zlaqhp_ scales the first lower packed off-diagonal active entry");
        ASSERT_EQ_DBL(creal(ap[4]), -24.0, 1.0e-12,
                      "zlaqhp_ scales the second lower packed off-diagonal active entry");
        ASSERT_EQ_DBL(creal(ap[5]), -48.0, 1.0e-12,
                      "zlaqhp_ scales the final lower packed diagonal using only the real part");
        ASSERT_EQ_DBL(cimag(ap[5]), 0.0, 1.0e-12,
                      "zlaqhp_ clears the lower packed diagonal imaginary part");
        ASSERT_EQ_DBL(creal(storage[0]), 80.0, 1.0e-12,
                      "zlaqhp_ preserves the invalid-uplo leading packed sentinel");
        ASSERT_EQ_DBL(creal(storage[7]), 81.0, 1.0e-12,
                      "zlaqhp_ preserves the invalid-uplo trailing packed sentinel");
    }
}

static void test_zlaqhp_lower_subset_nonunit_packed_layout(void) {
    TEST_CASE("Lower active subset in a non-unit packed layout scales only the active entries");
    {
        char uplo = 'l';
        int n = 3;
        double _Complex storage[8] = {ZC(80.0, 0.0), ZC(1.0, 10.0), ZC(-1.0, 2.0), ZC(0.5, 1.0),
                                      ZC(2.0, 20.0), ZC(-2.0, 3.0), ZC(-3.0, 30.0), ZC(81.0, 0.0)};
        double _Complex *ap = storage + 1;
        double s[3] = {2.0, 3.0, 4.0};
        double scond = 0.05;
        double amax = 30.0;
        char equed = '?';

        zlaqhp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "zlaqhp_ scales the lower active subset");
        ASSERT_EQ_DBL(creal(ap[1]), -6.0, 1.0e-12,
                      "zlaqhp_ scales the first lower packed off-diagonal active entry");
        ASSERT_EQ_DBL(cimag(ap[2]), 8.0, 1.0e-12,
                      "zlaqhp_ scales the second lower packed off-diagonal active entry");
        ASSERT_EQ_DBL(creal(ap[5]), -48.0, 1.0e-12,
                      "zlaqhp_ scales the final lower packed diagonal using only the real part");
        ASSERT_EQ_DBL(creal(storage[0]), 80.0, 1.0e-12,
                      "zlaqhp_ preserves the valid-lower leading packed sentinel");
        ASSERT_EQ_DBL(creal(storage[7]), 81.0, 1.0e-12,
                      "zlaqhp_ preserves the valid-lower trailing packed sentinel");
    }
}

static void test_zlaqhp_no_equilibration_nonunit_packed_layout(void) {
    TEST_CASE("No equilibration in a non-unit packed layout leaves the active subset unchanged");
    {
        char uplo = 'u';
        int n = 3;
        double _Complex storage[8] = {ZC(70.0, 0.0), ZC(1.0, 10.0), ZC(-1.0, 2.0), ZC(2.0, 20.0),
                                      ZC(0.5, 1.0), ZC(-2.0, 3.0), ZC(-3.0, 30.0), ZC(71.0, 0.0)};
        double _Complex *ap = storage + 1;
        double s[3] = {2.0, 3.0, 4.0};
        double scond = 0.5;
        double amax = 30.0;
        char equed = '?';

        zlaqhp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "zlaqhp_ skips equilibration inside the safe range");
        ASSERT_EQ_DBL(cimag(ap[0]), 10.0, 1.0e-12,
                      "zlaqhp_ preserves the diagonal imaginary part when it skips equilibration");
        ASSERT_EQ_DBL(creal(ap[1]), -1.0, 1.0e-12,
                      "zlaqhp_ leaves the active upper off-diagonal entry unchanged");
        ASSERT_EQ_DBL(creal(storage[7]), 71.0, 1.0e-12,
                      "zlaqhp_ preserves the packed sentinel when it skips equilibration");
    }
}

static void test_zlaqhp_boundary_quick_return_nonunit_packed_layout(void) {
    TEST_CASE("Boundary quick return in a non-unit packed layout leaves the packed storage unchanged");
    {
        char uplo = 'U';
        int n = 0;
        double _Complex storage[4] = {ZC(90.0, 0.0), ZC(9.0, 3.0), ZC(91.0, 0.0), ZC(92.0, 0.0)};
        double _Complex *ap = storage + 1;
        double s[1] = {2.0};
        double scond = 0.01;
        double amax = 9.0;
        char equed = '?';

        zlaqhp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('N', equed, "zlaqhp_ reports no equilibration on a quick return");
        ASSERT_EQ_DBL(creal(ap[0]), 9.0, 1.0e-12,
                      "zlaqhp_ preserves the boundary real part on quick return");
        ASSERT_EQ_DBL(cimag(ap[0]), 3.0, 1.0e-12,
                      "zlaqhp_ preserves the boundary imaginary part on quick return");
        ASSERT_EQ_DBL(creal(storage[3]), 92.0, 1.0e-12,
                      "zlaqhp_ preserves boundary packed padding on quick return");
    }
}

int main(void) {
    test_zlaqhp_upper_subset_nonunit_packed_layout();
    test_zlaqhp_detects_invalid_uplo_nonunit_packed_layout();
    test_zlaqhp_lower_subset_nonunit_packed_layout();
    test_zlaqhp_no_equilibration_nonunit_packed_layout();
    test_zlaqhp_boundary_quick_return_nonunit_packed_layout();
    print_test_summary("zlaqhp_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}