/* Deterministic tests for dtrsen_. */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static void test_dtrsen_basic(void) {
    TEST_SUITE("dtrsen_ basic");

    TEST_CASE("Rejects invalid compq and negative n");
    {
        char compq = 'X';
        char select = 'N';
        int n = 0;
        int ldt = 1;
        int ldq = 1;
        int m = -1;
        int lwork = 1;
        int iwork = 0;
        int liwork = 1;
        int info = 0;
        double t[1] = {0.0};
        double q[1] = {0.0};
        double w[1] = {0.0};
        double s = 0.0;
        double sep = 0.0;
        double work[1] = {0.0};

        dtrsen_(&compq, &select, &n, t, &ldt, q, &ldq, w, &m, &s, &sep, work, &lwork, &iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "dtrsen_ rejects invalid compq");

        compq = 'N';
        n = -1;
        info = 0;
        dtrsen_(&compq, &select, &n, t, &ldt, q, &ldq, w, &m, &s, &sep, work, &lwork, &iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -3, "dtrsen_ rejects negative n");
    }

    TEST_CASE("1x1 case returns diagonal eigenvalue and identity Q");
    {
        char compq = 'V';
        char select = 'N';
        int n = 1;
        int ldt = 1;
        int ldq = 1;
        int m = -1;
        int lwork = 1;
        int iwork = 0;
        int liwork = 1;
        int info = -1;
        double t[1] = {3.0};
        double q[1] = {0.0};
        double w[1] = {0.0};
        double s = 0.0;
        double sep = 0.0;
        double work[1] = {0.0};

        dtrsen_(&compq, &select, &n, t, &ldt, q, &ldq, w, &m, &s, &sep, work, &lwork, &iwork, &liwork, &info);

        ASSERT_EQ_INT(info, 0, "dtrsen_ accepts 1x1 input");
        ASSERT_EQ_INT(m, 1, "dtrsen_ reports one selected block in the stub path");
        ASSERT_EQ_DBL(w[0], 3.0, 1.0e-12, "dtrsen_ copies the Schur diagonal into w");
        ASSERT_EQ_DBL(s, 1.0, 1.0e-12, "dtrsen_ returns unit reciprocal condition number placeholder");
        ASSERT_EQ_DBL(sep, 1.0, 1.0e-12, "dtrsen_ returns unit separation placeholder");
        ASSERT_EQ_DBL(q[0], 1.0, 1.0e-12, "dtrsen_ initializes Q to identity when compq='V'");
    }
}

int main(void) {
    srand(42);
    test_dtrsen_basic();
    print_test_summary("dtrsen_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
