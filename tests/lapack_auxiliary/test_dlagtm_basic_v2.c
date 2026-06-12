#include "../test_common.h"

extern void dlagtm_(char *trans, int *n, int *nrhs, double *alpha, double *dl, double *d, double *du, double *x,
                    int *ldx, double *beta, double *b, int *ldb);

static void test_dlagtm_basic_v2(void) {
    TEST_SUITE("dlagtm_ basic v2");

    TEST_CASE("Detects invalid alpha in subset block and preserves padded B");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        int ldx = 4;
        int ldb = 4;
        double alpha = 2.0;
        double beta = 1.0;
        double dl[1] = {5.0};
        double d[2] = {1.0, 2.0};
        double du[1] = {3.0};
        double x[4] = {1.0, 2.0, 90.0, 91.0};
        double b[4] = {7.0, 8.0, 70.0, 71.0};

        dlagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_DBL(b[0], 7.0, 1.0e-12, "dlagtm detect invalid alpha subset b0");
        ASSERT_EQ_DBL(b[1], 8.0, 1.0e-12, "dlagtm detect invalid alpha subset b1");
        ASSERT_EQ_DBL(b[2], 70.0, 1.0e-12, "dlagtm detect invalid alpha subset guard0");
        ASSERT_EQ_DBL(b[3], 71.0, 1.0e-12, "dlagtm detect invalid alpha subset guard1");
    }

    TEST_CASE("Subset no-transpose updates only active rows in padded right-hand sides");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 2;
        int ldx = 4;
        int ldb = 4;
        double alpha = 1.0;
        double beta = 0.0;
        double dl[1] = {5.0};
        double d[2] = {1.0, 2.0};
        double du[1] = {3.0};
        double x[8] = {1.0, 2.0, 90.0, 91.0, 4.0, 5.0, 92.0, 93.0};
        double b[8] = {10.0, 11.0, 70.0, 71.0, 12.0, 13.0, 72.0, 73.0};

        dlagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_DBL(b[0], 7.0, 1.0e-12, "dlagtm subset n col0 row0");
        ASSERT_EQ_DBL(b[1], 9.0, 1.0e-12, "dlagtm subset n col0 row1");
        ASSERT_EQ_DBL(b[2], 70.0, 1.0e-12, "dlagtm subset n col0 guard");
        ASSERT_EQ_DBL(b[4], 19.0, 1.0e-12, "dlagtm subset n col1 row0");
        ASSERT_EQ_DBL(b[5], 30.0, 1.0e-12, "dlagtm subset n col1 row1");
        ASSERT_EQ_DBL(b[6], 72.0, 1.0e-12, "dlagtm subset n col1 guard");
    }

    TEST_CASE("Subset transpose with alpha minus one preserves padded rows");
    {
        char trans = 'T';
        int n = 2;
        int nrhs = 1;
        int ldx = 4;
        int ldb = 4;
        double alpha = -1.0;
        double beta = 1.0;
        double dl[1] = {5.0};
        double d[2] = {1.0, 2.0};
        double du[1] = {3.0};
        double x[4] = {1.0, 2.0, 90.0, 91.0};
        double b[4] = {1.0, 2.0, 70.0, 71.0};

        dlagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_DBL(b[0], -10.0, 1.0e-12, "dlagtm subset t row0");
        ASSERT_EQ_DBL(b[1], -5.0, 1.0e-12, "dlagtm subset t row1");
        ASSERT_EQ_DBL(b[2], 70.0, 1.0e-12, "dlagtm subset t guard0");
        ASSERT_EQ_DBL(b[3], 71.0, 1.0e-12, "dlagtm subset t guard1");
    }

    TEST_CASE("Subset single-row boundary overwrites only active entries when beta is zero");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = 2;
        int ldx = 3;
        int ldb = 3;
        double alpha = 1.0;
        double beta = 0.0;
        double d[1] = {7.0};
        double x[6] = {3.0, 90.0, 91.0, 4.0, 92.0, 93.0};
        double b[6] = {1.0, 50.0, 51.0, 2.0, 52.0, 53.0};

        dlagtm_(&trans, &n, &nrhs, &alpha, NULL, d, NULL, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_DBL(b[0], 21.0, 1.0e-12, "dlagtm subset boundary col0 row0");
        ASSERT_EQ_DBL(b[1], 50.0, 1.0e-12, "dlagtm subset boundary col0 guard");
        ASSERT_EQ_DBL(b[3], 28.0, 1.0e-12, "dlagtm subset boundary col1 row0");
        ASSERT_EQ_DBL(b[4], 52.0, 1.0e-12, "dlagtm subset boundary col1 guard");
    }
}

int main(void) {
    srand(42);
    test_dlagtm_basic_v2();
    print_test_summary("dlagtm_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
