/* Test for dptcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>

static void test_dptcon_basic(void) {
    TEST_SUITE("dptcon_ basic");

    TEST_CASE("negative n reports an error");
    {
        int n = -2;
        int info = 77;
        double d[1] = {1.0};
        double e[1] = {0.0};
        double anorm = 5.0;
        double rcond = 9.0;
        double work[1] = {0.0};

        dptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(-1, info, "dptcon negative n info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "dptcon negative n resets rcond");
    }

    TEST_CASE("n=0 quick-return sets unit reciprocal condition number");
    {
        int n = 0;
        int info = -123;
        double d[1] = {NAN};
        double e[1] = {INFINITY};
        double anorm = 7.0;
        double rcond = -1.0;
        double work[1] = {-0.0};
        const double expected_d[1] = {NAN};
        const double expected_e[1] = {INFINITY};
        const double expected_work[1] = {-0.0};

        dptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "dptcon n=0 info");
        ASSERT_EQ_DBL(rcond, 1.0, 0.0, "dptcon n=0 rcond");
        ASSERT_TRUE(compare_double_array_ieee(d, expected_d, 1, 0.0), "dptcon preserves d");
        ASSERT_TRUE(compare_double_array_ieee(e, expected_e, 1, 0.0), "dptcon preserves e");
        ASSERT_TRUE(compare_double_array_ieee(work, expected_work, 1, 0.0), "dptcon preserves work");
    }

    TEST_CASE("1x1 conservative estimate");
    {
        int n = 1;
        int info = -1;
        double d[1] = {4.0};
        double e[1] = {0.0};
        double anorm = 8.0;
        double rcond = -1.0;
        double work[1] = {0.0};

        dptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "dptcon info");
        ASSERT_EQ_DBL(rcond, 0.5, 1.0E-12, "dptcon rcond");
    }

    TEST_CASE("uses the smallest positive diagonal in the conservative estimate");
    {
        int n = 3;
        int info = -1;
        double d[3] = {4.0, 2.0, 6.0};
        double e[2] = {0.25, -0.5};
        double anorm = 8.0;
        double expected_rcond = 12.0 / 73.0;
        double rcond = -1.0;
        double work[3] = {0.0, 0.0, 0.0};

        dptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "dptcon multi-element info");
        ASSERT_EQ_DBL(rcond, expected_rcond, 1.0E-12, "dptcon multi-element rcond");
    }

    TEST_CASE("returns zero rcond when a factored diagonal is nonpositive");
    {
        int n = 2;
        int info = -1;
        double d[2] = {4.0, 0.0};
        double e[1] = {0.5};
        double anorm = 4.0;
        double rcond = -1.0;
        double work[2] = {0.0, 0.0};

        dptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "dptcon nonpositive factor info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "dptcon nonpositive factor rcond");
    }

    TEST_CASE("zero anorm leaves reciprocal condition number at zero");
    {
        int n = 2;
        int info = -1;
        double d[2] = {4.0, 2.0};
        double e[1] = {0.5};
        double anorm = 0.0;
        double rcond = -1.0;
        double work[2] = {0.0, 0.0};

        dptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "dptcon zero anorm info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "dptcon zero anorm rcond");
    }

    TEST_CASE("conservative estimate is clamped to one");
    {
        int n = 2;
        int info = -1;
        double d[2] = {4.0, 2.0};
        double e[1] = {0.5};
        double anorm = 1.0;
        double rcond = -1.0;
        double work[2] = {0.0, 0.0};

        dptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "dptcon clamp info");
        ASSERT_EQ_DBL(rcond, 1.0, 0.0, "dptcon clamp rcond");
    }

    TEST_CASE("accounts for off-diagonal coupling in the inverse norm");
    {
        int n = 2;
        int info = -1;
        double d[2] = {4.0, 3.0};
        double e[1] = {1.0};
        double anorm = 5.0;
        double rcond = -1.0;
        double work[2] = {0.0, 0.0};

        dpttrf_(&n, d, e, &info);
        ASSERT_EQ_INT(0, info, "dpttrf factorization info");

        info = -1;
        dptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "dptcon coupled info");
        ASSERT_EQ_DBL(rcond, 11.0 / 25.0, 1.0E-12, "dptcon coupled rcond");
    }
}

int main(void) {
    srand(42);
    test_dptcon_basic();
    print_test_summary("dptcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
