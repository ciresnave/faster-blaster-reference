/* Deterministic tests for dlatdf_. */
#include "../test_common.h"

extern void dlatdf_(int *ijob, int *n, double *z, int *ldz, double *rhs, double *rdsum, double *rdscal, int *ipiv,
                    int *jpiv);

static void test_dlatdf_basic(void) {
    TEST_SUITE("dlatdf_ basic");

    TEST_CASE("Uses the inverse-column heuristic for ijob=2");
    {
        int ijob = 2;
        int n = 2;
        int ldz = 2;
        double z[4] = {2.0, 0.0, 0.0, 4.0};
        double rhs[2] = {0.1, 0.0};
        double rdsum = 0.0;
        double rdscal = 0.0;
        int ipiv[2] = {1, 2};
        int jpiv[2] = {1, 2};

        dlatdf_(&ijob, &n, z, &ldz, rhs, &rdsum, &rdscal, ipiv, jpiv);

        ASSERT_EQ_DBL(rhs[0], 0.55, 1.0e-12, "dlatdf_ chooses the larger ijob=2 candidate");
        ASSERT_EQ_DBL(rhs[1], 0.0, 0.0, "dlatdf_ keeps the orthogonal component at zero");
        ASSERT_EQ_DBL(rdscal, 0.55, 1.0e-12, "dlatdf_ updates rdscal for ijob=2");
        ASSERT_EQ_DBL(rdsum, 1.0, 1.0e-12, "dlatdf_ updates rdsum for ijob=2");
    }
}

int main(void) {
    srand(42);
    test_dlatdf_basic();
    print_test_summary("dlatdf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
