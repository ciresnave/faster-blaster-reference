/* Deterministic tests for slatdf_. */
#include "../test_common.h"

extern void slatdf_(int *ijob, int *n, float *z, int *ldz, float *rhs, float *rdsum, float *rdscal, int *ipiv,
                    int *jpiv);

static void test_slatdf_basic(void) {
    TEST_SUITE("slatdf_ basic");

    TEST_CASE("Chooses the larger default-branch solution from LU factors");
    {
        int ijob = 0;
        int n = 2;
        int ldz = 2;
        float z[4] = {2.0F, 0.5F, 1.0F, 1.5F};
        float rhs[2] = {0.0F, 0.0F};
        float rdsum = 0.0F;
        float rdscal = 0.0F;
        int ipiv[2] = {1, 2};
        int jpiv[2] = {1, 2};

        slatdf_(&ijob, &n, z, &ldz, rhs, &rdsum, &rdscal, ipiv, jpiv);

        ASSERT_EQ_FLT(rhs[0], -1.0F, 1.0e-6F, "slatdf_ computes the first solution entry");
        ASSERT_EQ_FLT(rhs[1], 1.0F, 1.0e-6F, "slatdf_ computes the second solution entry");
        ASSERT_EQ_FLT(rdscal, 1.0F, 0.0F, "slatdf_ updates rdscal from the solved vector");
        ASSERT_EQ_FLT(rdsum, 2.0F, 1.0e-6F, "slatdf_ accumulates the sum of squares");
    }
}

int main(void) {
    srand(42);
    test_slatdf_basic();
    print_test_summary("slatdf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
