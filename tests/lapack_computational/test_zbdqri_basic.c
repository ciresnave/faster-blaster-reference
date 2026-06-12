/* Deterministic tests for zbdqri_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_zbdqri_basic(void) {
    TEST_SUITE("zbdqri_ basic");

    TEST_CASE("Rejects negative size");
    {
        int n = -1;
        int ldu = 1;
        int ldv = 1;
        int info = 0;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double _Complex u[1] = {0.0};
        double _Complex v[1] = {0.0};
        double work[1] = {0.0};

        zbdqri_(&n, d, e, u, &ldu, v, &ldv, work, &info);
        ASSERT_EQ_INT(info, -1, "zbdqri_ rejects negative size");
    }

    TEST_CASE("Rejects short leading dimensions");
    {
        int n = 2;
        int ldu = 1;
        int ldv = 2;
        int info = 0;
        double d[2] = {3.0, 1.0};
        double e[2] = {0.0, 0.0};
        double _Complex u[4] = {0.0};
        double _Complex v[4] = {0.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        zbdqri_(&n, d, e, u, &ldu, v, &ldv, work, &info);
        ASSERT_EQ_INT(info, -5, "zbdqri_ rejects short U leading dimension");
    }

    TEST_CASE("Initializes U and V to identity");
    {
        int n = 2;
        int ldu = 2;
        int ldv = 2;
        int info = -1;
        double d[2] = {3.0, 1.0};
        double e[2] = {0.0, 0.0};
        double _Complex u[4] = {7.0, 7.0, 7.0, 7.0};
        double _Complex v[4] = {9.0, 9.0, 9.0, 9.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        zbdqri_(&n, d, e, u, &ldu, v, &ldv, work, &info);
        ASSERT_EQ_INT(info, 0, "zbdqri_ accepts valid bidiagonal data");
        ASSERT_EQ_DBL(creal(u[0]), 1.0, 1.0E-12, "zbdqri_ sets U(0,0) real part");
        ASSERT_EQ_DBL(creal(u[1]), 0.0, 1.0E-12, "zbdqri_ clears U(1,0) real part");
        ASSERT_EQ_DBL(creal(u[2]), 0.0, 1.0E-12, "zbdqri_ clears U(0,1) real part");
        ASSERT_EQ_DBL(creal(u[3]), 1.0, 1.0E-12, "zbdqri_ sets U(1,1) real part");
        ASSERT_EQ_DBL(cimag(u[0]), 0.0, 1.0E-12, "zbdqri_ keeps U(0,0) imaginary part zero");
        ASSERT_EQ_DBL(creal(v[0]), 1.0, 1.0E-12, "zbdqri_ sets V(0,0) real part");
        ASSERT_EQ_DBL(creal(v[1]), 0.0, 1.0E-12, "zbdqri_ clears V(1,0) real part");
        ASSERT_EQ_DBL(creal(v[2]), 0.0, 1.0E-12, "zbdqri_ clears V(0,1) real part");
        ASSERT_EQ_DBL(creal(v[3]), 1.0, 1.0E-12, "zbdqri_ sets V(1,1) real part");
        ASSERT_EQ_DBL(cimag(v[0]), 0.0, 1.0E-12, "zbdqri_ keeps V(0,0) imaginary part zero");
    }
}

int main(void) {
    test_zbdqri_basic();
    print_test_summary("zbdqri_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
