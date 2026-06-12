/* Deterministic tests for cbdqri_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_cbdqri_basic(void) {
    TEST_SUITE("cbdqri_ basic");

    TEST_CASE("Rejects negative size");
    {
        int n = -1;
        int ldu = 1;
        int ldv = 1;
        int info = 0;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float _Complex u[1] = {0.0F};
        float _Complex v[1] = {0.0F};
        float work[1] = {0.0F};

        cbdqri_(&n, d, e, u, &ldu, v, &ldv, work, &info);
        ASSERT_EQ_INT(info, -1, "cbdqri_ rejects negative size");
    }

    TEST_CASE("Rejects short leading dimensions");
    {
        int n = 2;
        int ldu = 1;
        int ldv = 2;
        int info = 0;
        float d[2] = {3.0F, 1.0F};
        float e[2] = {0.0F, 0.0F};
        float _Complex u[4] = {0.0F};
        float _Complex v[4] = {0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        cbdqri_(&n, d, e, u, &ldu, v, &ldv, work, &info);
        ASSERT_EQ_INT(info, -5, "cbdqri_ rejects short U leading dimension");
    }

    TEST_CASE("Initializes U and V to identity");
    {
        int n = 2;
        int ldu = 2;
        int ldv = 2;
        int info = -1;
        float d[2] = {3.0F, 1.0F};
        float e[2] = {0.0F, 0.0F};
        float _Complex u[4] = {7.0F, 7.0F, 7.0F, 7.0F};
        float _Complex v[4] = {9.0F, 9.0F, 9.0F, 9.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        cbdqri_(&n, d, e, u, &ldu, v, &ldv, work, &info);
        ASSERT_EQ_INT(info, 0, "cbdqri_ accepts valid bidiagonal data");
        ASSERT_EQ_FLT(crealf(u[0]), 1.0F, 1.0E-6F, "cbdqri_ sets U(0,0) real part");
        ASSERT_EQ_FLT(crealf(u[1]), 0.0F, 1.0E-6F, "cbdqri_ clears U(1,0) real part");
        ASSERT_EQ_FLT(crealf(u[2]), 0.0F, 1.0E-6F, "cbdqri_ clears U(0,1) real part");
        ASSERT_EQ_FLT(crealf(u[3]), 1.0F, 1.0E-6F, "cbdqri_ sets U(1,1) real part");
        ASSERT_EQ_FLT(cimagf(u[0]), 0.0F, 1.0E-6F, "cbdqri_ keeps U(0,0) imaginary part zero");
        ASSERT_EQ_FLT(crealf(v[0]), 1.0F, 1.0E-6F, "cbdqri_ sets V(0,0) real part");
        ASSERT_EQ_FLT(crealf(v[1]), 0.0F, 1.0E-6F, "cbdqri_ clears V(1,0) real part");
        ASSERT_EQ_FLT(crealf(v[2]), 0.0F, 1.0E-6F, "cbdqri_ clears V(0,1) real part");
        ASSERT_EQ_FLT(crealf(v[3]), 1.0F, 1.0E-6F, "cbdqri_ sets V(1,1) real part");
        ASSERT_EQ_FLT(cimagf(v[0]), 0.0F, 1.0E-6F, "cbdqri_ keeps V(0,0) imaginary part zero");
    }
}

int main(void) {
    test_cbdqri_basic();
    print_test_summary("cbdqri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
