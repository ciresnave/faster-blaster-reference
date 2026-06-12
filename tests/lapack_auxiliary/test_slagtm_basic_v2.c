#include "../test_common.h"

extern void slagtm_(char *trans, int *n, int *nrhs, float *alpha, float *dl, float *d, float *du, float *x, int *ldx,
                    float *beta, float *b, int *ldb);

static void test_slagtm_basic_v2(void) {
    TEST_SUITE("slagtm_ basic v2");

    TEST_CASE("Detects invalid alpha in subset block and preserves padded B");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        int ldx = 4;
        int ldb = 4;
        float alpha = 2.0F;
        float beta = 1.0F;
        float dl[1] = {5.0F};
        float d[2] = {1.0F, 2.0F};
        float du[1] = {3.0F};
        float x[4] = {1.0F, 2.0F, 90.0F, 91.0F};
        float b[4] = {7.0F, 8.0F, 70.0F, 71.0F};

        slagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_FLT(b[0], 7.0F, 1.0e-6F, "slagtm detect invalid alpha subset b0");
        ASSERT_EQ_FLT(b[1], 8.0F, 1.0e-6F, "slagtm detect invalid alpha subset b1");
        ASSERT_EQ_FLT(b[2], 70.0F, 1.0e-6F, "slagtm detect invalid alpha subset guard0");
        ASSERT_EQ_FLT(b[3], 71.0F, 1.0e-6F, "slagtm detect invalid alpha subset guard1");
    }

    TEST_CASE("Subset no-transpose updates only active rows in padded right-hand sides");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 2;
        int ldx = 4;
        int ldb = 4;
        float alpha = 1.0F;
        float beta = 0.0F;
        float dl[1] = {5.0F};
        float d[2] = {1.0F, 2.0F};
        float du[1] = {3.0F};
        float x[8] = {1.0F, 2.0F, 90.0F, 91.0F, 4.0F, 5.0F, 92.0F, 93.0F};
        float b[8] = {10.0F, 11.0F, 70.0F, 71.0F, 12.0F, 13.0F, 72.0F, 73.0F};

        slagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_FLT(b[0], 7.0F, 1.0e-6F, "slagtm subset n col0 row0");
        ASSERT_EQ_FLT(b[1], 9.0F, 1.0e-6F, "slagtm subset n col0 row1");
        ASSERT_EQ_FLT(b[2], 70.0F, 1.0e-6F, "slagtm subset n col0 guard");
        ASSERT_EQ_FLT(b[4], 19.0F, 1.0e-6F, "slagtm subset n col1 row0");
        ASSERT_EQ_FLT(b[5], 30.0F, 1.0e-6F, "slagtm subset n col1 row1");
        ASSERT_EQ_FLT(b[6], 72.0F, 1.0e-6F, "slagtm subset n col1 guard");
    }

    TEST_CASE("Subset transpose with alpha minus one preserves padded rows");
    {
        char trans = 'T';
        int n = 2;
        int nrhs = 1;
        int ldx = 4;
        int ldb = 4;
        float alpha = -1.0F;
        float beta = 1.0F;
        float dl[1] = {5.0F};
        float d[2] = {1.0F, 2.0F};
        float du[1] = {3.0F};
        float x[4] = {1.0F, 2.0F, 90.0F, 91.0F};
        float b[4] = {1.0F, 2.0F, 70.0F, 71.0F};

        slagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_FLT(b[0], -10.0F, 1.0e-6F, "slagtm subset t row0");
        ASSERT_EQ_FLT(b[1], -5.0F, 1.0e-6F, "slagtm subset t row1");
        ASSERT_EQ_FLT(b[2], 70.0F, 1.0e-6F, "slagtm subset t guard0");
        ASSERT_EQ_FLT(b[3], 71.0F, 1.0e-6F, "slagtm subset t guard1");
    }

    TEST_CASE("Subset single-row boundary overwrites only active entries when beta is zero");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = 2;
        int ldx = 3;
        int ldb = 3;
        float alpha = 1.0F;
        float beta = 0.0F;
        float d[1] = {7.0F};
        float x[6] = {3.0F, 90.0F, 91.0F, 4.0F, 92.0F, 93.0F};
        float b[6] = {1.0F, 50.0F, 51.0F, 2.0F, 52.0F, 53.0F};

        slagtm_(&trans, &n, &nrhs, &alpha, NULL, d, NULL, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_FLT(b[0], 21.0F, 1.0e-6F, "slagtm subset boundary col0 row0");
        ASSERT_EQ_FLT(b[1], 50.0F, 1.0e-6F, "slagtm subset boundary col0 guard");
        ASSERT_EQ_FLT(b[3], 28.0F, 1.0e-6F, "slagtm subset boundary col1 row0");
        ASSERT_EQ_FLT(b[4], 52.0F, 1.0e-6F, "slagtm subset boundary col1 guard");
    }
}

int main(void) {
    srand(42);
    test_slagtm_basic_v2();
    print_test_summary("slagtm_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
