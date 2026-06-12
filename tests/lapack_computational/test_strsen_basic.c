/* Deterministic tests for strsen_. */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static void test_strsen_basic(void) {
    TEST_SUITE("strsen_ basic");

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
        float t[1] = {0.0F};
        float q[1] = {0.0F};
        float w[1] = {0.0F};
        float s = 0.0F;
        float sep = 0.0F;
        float work[1] = {0.0F};

        strsen_(&compq, &select, &n, t, &ldt, q, &ldq, w, &m, &s, &sep, work, &lwork, &iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "strsen_ rejects invalid compq");

        compq = 'N';
        n = -1;
        info = 0;
        strsen_(&compq, &select, &n, t, &ldt, q, &ldq, w, &m, &s, &sep, work, &lwork, &iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -3, "strsen_ rejects negative n");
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
        float t[1] = {3.0F};
        float q[1] = {0.0F};
        float w[1] = {0.0F};
        float s = 0.0F;
        float sep = 0.0F;
        float work[1] = {0.0F};

        strsen_(&compq, &select, &n, t, &ldt, q, &ldq, w, &m, &s, &sep, work, &lwork, &iwork, &liwork, &info);

        ASSERT_EQ_INT(info, 0, "strsen_ accepts 1x1 input");
        ASSERT_EQ_INT(m, 1, "strsen_ reports one selected block in the stub path");
        ASSERT_EQ_FLT(w[0], 3.0F, 1.0e-6F, "strsen_ copies the Schur diagonal into w");
        ASSERT_EQ_FLT(s, 1.0F, 1.0e-6F, "strsen_ returns unit reciprocal condition number placeholder");
        ASSERT_EQ_FLT(sep, 1.0F, 1.0e-6F, "strsen_ returns unit separation placeholder");
        ASSERT_EQ_FLT(q[0], 1.0F, 1.0e-6F, "strsen_ initializes Q to identity when compq='V'");
    }
}

int main(void) {
    srand(42);
    test_strsen_basic();
    print_test_summary("strsen_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
