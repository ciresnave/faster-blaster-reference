/* Deterministic tests for sbdqri_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_sbdqri_basic(void) {
    TEST_SUITE("sbdqri_ basic");

    TEST_CASE("Rejects negative size");
    {
        int n = -1;
        int ldu = 1;
        int ldv = 1;
        int info = 0;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float u[1] = {0.0F};
        float v[1] = {0.0F};
        float work[1] = {0.0F};

        sbdqri_(&n, d, e, u, &ldu, v, &ldv, work, &info);
        ASSERT_EQ_INT(info, -1, "sbdqri_ rejects negative size");
    }

    TEST_CASE("Rejects short leading dimensions");
    {
        int n = 2;
        int ldu = 1;
        int ldv = 2;
        int info = 0;
        float d[2] = {3.0F, 1.0F};
        float e[2] = {0.0F, 0.0F};
        float u[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float v[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        sbdqri_(&n, d, e, u, &ldu, v, &ldv, work, &info);
        ASSERT_EQ_INT(info, -5, "sbdqri_ rejects short U leading dimension");
    }

    TEST_CASE("Initializes U and V to identity");
    {
        int n = 2;
        int ldu = 2;
        int ldv = 2;
        int info = -1;
        float d[2] = {3.0F, 1.0F};
        float e[2] = {0.0F, 0.0F};
        float u[4] = {7.0F, 7.0F, 7.0F, 7.0F};
        float v[4] = {9.0F, 9.0F, 9.0F, 9.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        sbdqri_(&n, d, e, u, &ldu, v, &ldv, work, &info);
        ASSERT_EQ_INT(info, 0, "sbdqri_ accepts valid bidiagonal data");
        ASSERT_EQ_FLT(u[0], 1.0F, 1.0E-6F, "sbdqri_ sets U(0,0)");
        ASSERT_EQ_FLT(u[1], 0.0F, 1.0E-6F, "sbdqri_ clears U(1,0)");
        ASSERT_EQ_FLT(u[2], 0.0F, 1.0E-6F, "sbdqri_ clears U(0,1)");
        ASSERT_EQ_FLT(u[3], 1.0F, 1.0E-6F, "sbdqri_ sets U(1,1)");
        ASSERT_EQ_FLT(v[0], 1.0F, 1.0E-6F, "sbdqri_ sets V(0,0)");
        ASSERT_EQ_FLT(v[1], 0.0F, 1.0E-6F, "sbdqri_ clears V(1,0)");
        ASSERT_EQ_FLT(v[2], 0.0F, 1.0E-6F, "sbdqri_ clears V(0,1)");
        ASSERT_EQ_FLT(v[3], 1.0F, 1.0E-6F, "sbdqri_ sets V(1,1)");
    }
}

int main(void) {
    test_sbdqri_basic();
    print_test_summary("sbdqri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
