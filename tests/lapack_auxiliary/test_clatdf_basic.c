/* Deterministic tests for clatdf_. */
#include "../test_common.h"

extern void clatdf_(int *ijob, int *n, float _Complex *z, int *ldz, float _Complex *rhs, float *rdsum, float *rdscal,
                    int *ipiv, int *jpiv);

static void assert_clatdf_close(float _Complex actual, float _Complex expected, float tolerance, const char *message) {
    ASSERT_TRUE(cabsf(actual - expected) <= tolerance, message);
}

static void test_clatdf_basic(void) {
    TEST_SUITE("clatdf_ basic");

    TEST_CASE("Chooses the larger complex default-branch solution from LU factors");
    {
        int ijob = 0;
        int n = 2;
        int ldz = 2;
        float _Complex z[4] = {csetf(2.0F, 0.0F), csetf(0.5F, 0.0F), csetf(1.0F, 0.0F), csetf(1.5F, 0.0F)};
        float _Complex rhs[2] = {csetf(0.0F, 0.0F), csetf(0.0F, 0.0F)};
        float rdsum = 0.0F;
        float rdscal = 0.0F;
        int ipiv[2] = {1, 2};
        int jpiv[2] = {1, 2};

        clatdf_(&ijob, &n, z, &ldz, rhs, &rdsum, &rdscal, ipiv, jpiv);

        assert_clatdf_close(rhs[0], csetf(-1.0F, 0.0F), 1.0e-5F, "clatdf_ computes the first solution entry");
        assert_clatdf_close(rhs[1], csetf(1.0F, 0.0F), 1.0e-5F, "clatdf_ computes the second solution entry");
        ASSERT_EQ_FLT(rdscal, 1.0F, 0.0F, "clatdf_ updates rdscal from the solved vector");
        ASSERT_EQ_FLT(rdsum, 2.0F, 1.0e-5F, "clatdf_ accumulates the complex sum of squares");
    }
}

int main(void) {
    srand(42);
    test_clatdf_basic();
    print_test_summary("clatdf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
