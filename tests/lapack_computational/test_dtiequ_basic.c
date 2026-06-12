/* Test for dtiequ_ - smoke test */
#include "../test_common.h"
#include <stdio.h>
#include <stdlib.h>

extern void dtiequ_(int *n, double *d, double *e, double *s, double *scond, double *amax, int *info);

static void test_dtiequ_basic(void) {
    TEST_SUITE("dtiequ_ basic");

    TEST_CASE("rejects negative n");
    {
        int n = -1;
        int info = 0;
        double d[1] = {2.0};
        double e[1] = {3.0};
        double s[1] = {9.0};
        double scond = 7.0;
        double amax = 5.0;

        dtiequ_(&n, d, e, s, &scond, &amax, &info);

        ASSERT_EQ_INT(-1, info, "dtiequ_ reports invalid n");
        ASSERT_EQ_DBL(s[0], 9.0, 0.0, "dtiequ_ leaves scaling untouched after n error");
        ASSERT_EQ_DBL(scond, 7.0, 0.0, "dtiequ_ leaves scond untouched after n error");
        ASSERT_EQ_DBL(amax, 5.0, 0.0, "dtiequ_ leaves amax untouched after n error");
    }

    TEST_CASE("quick-return with n=0 leaves outputs untouched");
    {
        int n = 0;
        int info = -1;
        double d[1] = {2.0};
        double e[1] = {3.0};
        double s[1] = {9.0};
        double scond = 7.0;
        double amax = 5.0;

        dtiequ_(&n, d, e, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "dtiequ_ quick return succeeds");
        ASSERT_EQ_DBL(s[0], 9.0, 0.0, "dtiequ_ quick return preserves scaling");
        ASSERT_EQ_DBL(scond, 7.0, 0.0, "dtiequ_ quick return preserves scond");
        ASSERT_EQ_DBL(amax, 5.0, 0.0, "dtiequ_ quick return preserves amax");
    }

    TEST_CASE("sets unit scaling and reports the maximum absolute tridiagonal entry");
    {
        int n = 3;
        int info = -1;
        double d[3] = {-2.0, 4.5, -1.5};
        double e[2] = {3.0, -6.0};
        double s[3] = {0.0, 0.0, 0.0};
        double scond = 0.0;
        double amax = 0.0;
        const double expected_s[3] = {1.0, 1.0, 1.0};

        dtiequ_(&n, d, e, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "dtiequ_ data case succeeds");
        ASSERT_TRUE(compare_double_array(s, expected_s, 3, 0.0), "dtiequ_ sets all scaling entries to one");
        ASSERT_EQ_DBL(scond, 1.0, 0.0, "dtiequ_ sets scond to one");
        ASSERT_EQ_DBL(amax, 6.0, 0.0, "dtiequ_ reports max absolute entry across d and e");
    }
}

int main(void) {
    srand(42);
    test_dtiequ_basic();
    print_test_summary("dtiequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
