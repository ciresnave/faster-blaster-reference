/* Deterministic tests for zlanht_. */
#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>

static void test_zlanht_basic(void) {
    TEST_SUITE("zlanht_ basic");

    TEST_CASE("returns the max absolute entry for M norm");
    {
        char norm = 'M';
        int n = 3;
        double d[3] = {1.0, -2.0, 3.0};
        double _Complex e[2] = {cset(3.0, 4.0), cset(0.0, 1.0)};

        ASSERT_EQ_DBL(zlanht_(&norm, &n, d, e), 5.0, 1.0e-12, "zlanht_ M norm");
    }

    TEST_CASE("returns the Hermitian tridiagonal infinity norm");
    {
        char norm = 'I';
        int n = 3;
        double d[3] = {1.0, -2.0, 3.0};
        double _Complex e[2] = {cset(3.0, 4.0), cset(0.0, 1.0)};

        ASSERT_EQ_DBL(zlanht_(&norm, &n, d, e), 8.0, 1.0e-12, "zlanht_ infinity norm");
    }

    TEST_CASE("returns the Frobenius norm for F norm");
    {
        char norm = 'F';
        int n = 3;
        double d[3] = {1.0, -2.0, 3.0};
        double _Complex e[2] = {cset(3.0, 4.0), cset(0.0, 1.0)};

        ASSERT_EQ_DBL(zlanht_(&norm, &n, d, e), sqrt(66.0), 1.0e-12, "zlanht_ Frobenius norm");
    }

    TEST_CASE("non-positive size returns zero");
    {
        char norm = 'M';
        int n = 0;
        double d[1] = {9.0};
        double _Complex e[1] = {cset(8.0, 7.0)};

        ASSERT_EQ_DBL(zlanht_(&norm, &n, d, e), 0.0, 0.0, "zlanht_ zero size");
    }
}

int main(void) {
    srand(42);
    test_zlanht_basic();
    print_test_summary("zlanht_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
