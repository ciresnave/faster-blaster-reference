#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>

static void test_zptcon_basic(void) {
    TEST_SUITE("zptcon_ basic");

    TEST_CASE("negative n reports an error");
    {
        int n = -2;
        int info = 77;
        double d[1] = {1.0};
        double _Complex e[1] = {0.0};
        double anorm = 5.0;
        double rcond = 9.0;
        double work[1] = {0.0};

        zptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(-1, info, "zptcon negative n info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "zptcon negative n resets rcond");
    }

    TEST_CASE("n=0 quick-return sets unit reciprocal condition number");
    {
        int n = 0;
        int info = -123;
        double d[1] = {NAN};
        double _Complex e[1] = {0.0};
        double anorm = 7.0;
        double rcond = -1.0;
        double work[1] = {-0.0};
        const double expected_d[1] = {NAN};
        const double _Complex expected_e[1] = {0.0};
        const double expected_work[1] = {-0.0};

        zptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "zptcon n=0 info");
        ASSERT_EQ_DBL(rcond, 1.0, 0.0, "zptcon n=0 rcond");
        ASSERT_TRUE(compare_double_array_ieee(d, expected_d, 1, 0.0), "zptcon preserves d");
        ASSERT_TRUE(compare_complex_double_array_ieee(e, expected_e, 1, 0.0), "zptcon preserves e");
        ASSERT_TRUE(compare_double_array_ieee(work, expected_work, 1, 0.0), "zptcon preserves work");
    }

    TEST_CASE("1x1 conservative estimate");
    {
        int n = 1;
        int info = -1;
        double d[1] = {9.0};
        double _Complex e[1] = {0.0};
        double anorm = 18.0;
        double rcond = -1.0;
        double work[1] = {0.0};

        zptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "zptcon info");
        ASSERT_EQ_DBL(rcond, 0.5, 1.0E-12, "zptcon rcond");
    }

    TEST_CASE("uses the smallest positive diagonal in the conservative estimate");
    {
        int n = 3;
        int info = -1;
        double d[3] = {4.0, 2.0, 6.0};
        double _Complex e[2] = {cset(0.25, 0.5), cset(-0.5, 0.25)};
        double anorm = 8.0;
        double expected_rcond = 48.0 / (212.0 + 69.0 * sqrt(5.0));
        double rcond = -1.0;
        double work[3] = {0.0, 0.0, 0.0};

        zptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "zptcon multi-element info");
        ASSERT_EQ_DBL(rcond, expected_rcond, 1.0E-12, "zptcon multi-element rcond");
    }

    TEST_CASE("returns zero rcond when a factored diagonal is nonpositive");
    {
        int n = 2;
        int info = -1;
        double d[2] = {4.0, 0.0};
        double _Complex e[1] = {cset(0.5, 0.0)};
        double anorm = 4.0;
        double rcond = -1.0;
        double work[2] = {0.0, 0.0};

        zptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "zptcon nonpositive factor info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "zptcon nonpositive factor rcond");
    }

    TEST_CASE("accounts for Hermitian off-diagonal coupling in the inverse norm");
    {
        int n = 2;
        int info = -1;
        double d[2] = {4.0, 5.0};
        double _Complex e[1] = {cset(1.0, 1.0)};
        double anorm = 5.0 + sqrt(2.0);
        double expected_rcond = 18.0 / (anorm * anorm);
        double rcond = -1.0;
        double work[2] = {0.0, 0.0};

        zpttrf_(&n, d, e, &info);
        ASSERT_EQ_INT(0, info, "zpttrf factorization info");

        info = -1;
        zptcon_(&n, d, e, &anorm, &rcond, work, &info);

        ASSERT_EQ_INT(0, info, "zptcon coupled info");
        ASSERT_EQ_DBL(rcond, expected_rcond, 1.0E-12, "zptcon coupled rcond");
    }
}

int main(void) {
    srand(42);
    test_zptcon_basic();
    print_test_summary("zptcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
