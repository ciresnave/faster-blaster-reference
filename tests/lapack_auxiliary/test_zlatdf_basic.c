/* Deterministic tests for zlatdf_. */
#include "../test_common.h"

extern void zlatdf_(int *ijob, int *n, double _Complex *z, int *ldz, double _Complex *rhs, double *rdsum,
                    double *rdscal, int *ipiv, int *jpiv);

static void assert_zlatdf_close(double _Complex actual, double _Complex expected, double tolerance,
                                const char *message) {
    ASSERT_TRUE(cabs(actual - expected) <= tolerance, message);
}

static void test_zlatdf_basic(void) {
    TEST_SUITE("zlatdf_ basic");

    TEST_CASE("Uses the inverse-column heuristic for complex ijob=2");
    {
        int ijob = 2;
        int n = 2;
        int ldz = 2;
        double _Complex z[4] = {cset(2.0, 0.0), cset(0.0, 0.0), cset(0.0, 0.0), cset(4.0, 0.0)};
        double _Complex rhs[2] = {cset(0.25, 0.0), cset(0.0, 0.0)};
        double rdsum = 0.0;
        double rdscal = 0.0;
        int ipiv[2] = {1, 2};
        int jpiv[2] = {1, 2};

        zlatdf_(&ijob, &n, z, &ldz, rhs, &rdsum, &rdscal, ipiv, jpiv);

        assert_zlatdf_close(rhs[0], cset(0.625, 0.0), 1.0e-12, "zlatdf_ chooses the larger ijob=2 candidate");
        assert_zlatdf_close(rhs[1], cset(0.0, 0.0), 0.0, "zlatdf_ keeps the orthogonal component at zero");
        ASSERT_EQ_DBL(rdscal, 0.625, 1.0e-12, "zlatdf_ updates rdscal for ijob=2");
        ASSERT_EQ_DBL(rdsum, 1.0, 1.0e-12, "zlatdf_ updates rdsum for ijob=2");
    }
}

int main(void) {
    srand(42);
    test_zlatdf_basic();
    print_test_summary("zlatdf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
