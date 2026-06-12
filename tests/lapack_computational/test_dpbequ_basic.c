/* Test for dpbequ_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dpbequ_basic(void) {
    TEST_SUITE("dpbequ_ basic");
    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int kd = 1;
        double ab[1] = {NAN};
        int ldab = 1;
        double s[1] = {INFINITY};
        double scond = INFINITY;
        double amax = -0.0;
        int info = -123;
        const double expected_ab[1] = {NAN};
        const double expected_s[1] = {INFINITY};

        dpbequ_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "dpbequ n=0 info");
        ASSERT_TRUE(compare_double_array_ieee(ab, expected_ab, 1, 0.0), "dpbequ preserves ab");
        ASSERT_TRUE(compare_double_array_ieee(s, expected_s, 1, 0.0), "dpbequ preserves s");
        ASSERT_TRUE(isinf(scond), "dpbequ leaves scond");
        ASSERT_EQ_DBL(amax, -0.0, 0.0, "dpbequ leaves amax");
    }

    TEST_CASE("1x1 diagonal equilibration");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        int ldab = 1;
        int info = -1;
        double ab[1] = {4.0};
        double s[1] = {0.0};
        double scond = -1.0;
        double amax = -1.0;

        dpbequ_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "dpbequ info");
        ASSERT_EQ_DBL(s[0], 0.5, 1.0E-12, "dpbequ scale");
        ASSERT_EQ_DBL(scond, 1.0, 1.0E-12, "dpbequ scond");
        ASSERT_EQ_DBL(amax, 4.0, 1.0E-12, "dpbequ amax");
    }

    TEST_CASE("rejects invalid KD and LDAB");
    {
        char uplo = 'L';
        int n = 2;
        int kd = -1;
        int ldab = 1;
        int info = 0;
        double ab[2] = {4.0, 9.0};
        double s[2] = {0.0, 0.0};
        double scond = -1.0;
        double amax = -1.0;

        dpbequ_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &info);
        ASSERT_EQ_INT(-3, info, "dpbequ invalid kd info");

        kd = 1;
        ldab = 1;
        info = 0;
        dpbequ_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &info);
        ASSERT_EQ_INT(-5, info, "dpbequ invalid ldab info");
    }

    TEST_CASE("lower-band storage reads the diagonal from row zero");
    {
        char uplo = 'L';
        int n = 3;
        int kd = 1;
        int ldab = 2;
        int info = -1;
        double ab[6] = {4.0, 0.25, 9.0, 0.5, 16.0, 1.5};
        double s[3] = {0.0, 0.0, 0.0};
        double scond = -1.0;
        double amax = -1.0;

        dpbequ_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "dpbequ lower info");
        ASSERT_EQ_DBL(s[0], 0.5, 1.0E-12, "dpbequ lower s0");
        ASSERT_EQ_DBL(s[1], 0.3333333333333333, 1.0E-12, "dpbequ lower s1");
        ASSERT_EQ_DBL(s[2], 0.25, 1.0E-12, "dpbequ lower s2");
        ASSERT_EQ_DBL(scond, 0.5, 1.0E-12, "dpbequ lower scond");
        ASSERT_EQ_DBL(amax, 16.0, 1.0E-12, "dpbequ lower amax");
    }

    TEST_CASE("reports the one-based column of a nonpositive diagonal");
    {
        char uplo = 'L';
        int n = 3;
        int kd = 1;
        int ldab = 2;
        int info = -1;
        double ab[6] = {4.0, 0.25, 0.0, 0.5, 16.0, 1.5};
        double s[3] = {-1.0, -1.0, -1.0};
        double scond = -1.0;
        double amax = -1.0;

        dpbequ_(&uplo, &n, &kd, ab, &ldab, s, &scond, &amax, &info);

        ASSERT_EQ_INT(2, info, "dpbequ nonpositive diagonal info");
        ASSERT_EQ_DBL(s[0], 0.5, 1.0E-12, "dpbequ nonpositive diagonal first scale");
    }
}

int main(void) {
    srand(42);
    test_dpbequ_basic();
    print_test_summary("dpbequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
