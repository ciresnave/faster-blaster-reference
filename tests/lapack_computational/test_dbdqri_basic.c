/* Deterministic tests for dbdqri_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dbdqri_basic(void) {
    TEST_SUITE("dbdqri_ basic");

    TEST_CASE("Rejects negative size");
    {
        int n = -1;
        int ldu = 1;
        int ldv = 1;
        int info = 0;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double u[1] = {0.0};
        double v[1] = {0.0};
        double work[1] = {0.0};

        dbdqri_(&n, d, e, u, &ldu, v, &ldv, work, &info);
        ASSERT_EQ_INT(info, -1, "dbdqri_ rejects negative size");
    }

    TEST_CASE("Rejects short leading dimensions");
    {
        int n = 2;
        int ldu = 1;
        int ldv = 2;
        int info = 0;
        double d[2] = {3.0, 1.0};
        double e[2] = {0.0, 0.0};
        double u[4] = {0.0, 0.0, 0.0, 0.0};
        double v[4] = {0.0, 0.0, 0.0, 0.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        dbdqri_(&n, d, e, u, &ldu, v, &ldv, work, &info);
        ASSERT_EQ_INT(info, -5, "dbdqri_ rejects short U leading dimension");
    }

    TEST_CASE("Initializes U and V to identity");
    {
        int n = 2;
        int ldu = 2;
        int ldv = 2;
        int info = -1;
        double d[2] = {3.0, 1.0};
        double e[2] = {0.0, 0.0};
        double u[4] = {7.0, 7.0, 7.0, 7.0};
        double v[4] = {9.0, 9.0, 9.0, 9.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        dbdqri_(&n, d, e, u, &ldu, v, &ldv, work, &info);
        ASSERT_EQ_INT(info, 0, "dbdqri_ accepts valid bidiagonal data");
        ASSERT_EQ_DBL(u[0], 1.0, 1.0E-12, "dbdqri_ sets U(0,0)");
        ASSERT_EQ_DBL(u[1], 0.0, 1.0E-12, "dbdqri_ clears U(1,0)");
        ASSERT_EQ_DBL(u[2], 0.0, 1.0E-12, "dbdqri_ clears U(0,1)");
        ASSERT_EQ_DBL(u[3], 1.0, 1.0E-12, "dbdqri_ sets U(1,1)");
        ASSERT_EQ_DBL(v[0], 1.0, 1.0E-12, "dbdqri_ sets V(0,0)");
        ASSERT_EQ_DBL(v[1], 0.0, 1.0E-12, "dbdqri_ clears V(1,0)");
        ASSERT_EQ_DBL(v[2], 0.0, 1.0E-12, "dbdqri_ clears V(0,1)");
        ASSERT_EQ_DBL(v[3], 1.0, 1.0E-12, "dbdqri_ sets V(1,1)");
    }
}

int main(void) {
    test_dbdqri_basic();
    print_test_summary("dbdqri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
