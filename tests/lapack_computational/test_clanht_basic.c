/* Deterministic tests for clanht_. */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>

static void test_clanht_basic(void) {
    TEST_SUITE("clanht_ basic");

    TEST_CASE("returns the max absolute entry for M norm");
    {
        char norm = 'M';
        int n = 3;
        float d[3] = {1.0F, -2.0F, 3.0F};
        float _Complex e[2] = {csetf(3.0F, 4.0F), csetf(0.0F, 1.0F)};

        ASSERT_EQ_FLT(clanht_(&norm, &n, d, e), 5.0F, 1.0e-6F, "clanht_ M norm");
    }

    TEST_CASE("returns the Hermitian tridiagonal one norm");
    {
        char norm = '1';
        int n = 3;
        float d[3] = {1.0F, -2.0F, 3.0F};
        float _Complex e[2] = {csetf(3.0F, 4.0F), csetf(0.0F, 1.0F)};

        ASSERT_EQ_FLT(clanht_(&norm, &n, d, e), 8.0F, 1.0e-6F, "clanht_ one norm");
    }

    TEST_CASE("returns the Frobenius norm for F norm");
    {
        char norm = 'F';
        int n = 3;
        float d[3] = {1.0F, -2.0F, 3.0F};
        float _Complex e[2] = {csetf(3.0F, 4.0F), csetf(0.0F, 1.0F)};

        ASSERT_EQ_FLT(clanht_(&norm, &n, d, e), sqrtf(66.0F), 1.0e-5F, "clanht_ Frobenius norm");
    }

    TEST_CASE("non-positive size returns zero");
    {
        char norm = 'M';
        int n = 0;
        float d[1] = {9.0F};
        float _Complex e[1] = {csetf(8.0F, 7.0F)};

        ASSERT_EQ_FLT(clanht_(&norm, &n, d, e), 0.0F, 0.0F, "clanht_ zero size");
    }
}

int main(void) {
    srand(42);
    test_clanht_basic();
    print_test_summary("clanht_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
