#include "../test_common.h"

extern void clagtm_(char *trans, int *n, int *nrhs, float *alpha, float _Complex *dl, float _Complex *d,
                    float _Complex *du, float _Complex *x, int *ldx, float *beta, float _Complex *b, int *ldb);

static void test_clagtm_basic_v2(void) {
    TEST_SUITE("clagtm_ basic v2");

    TEST_CASE("Detects invalid alpha in subset block and preserves padded B");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        int ldx = 4;
        int ldb = 4;
        float alpha = 2.0F;
        float beta = 1.0F;
        float _Complex dl[1] = {__builtin_complex(5.0F, -1.0F)};
        float _Complex d[2] = {__builtin_complex(1.0F, 2.0F), __builtin_complex(-2.0F, 3.0F)};
        float _Complex du[1] = {__builtin_complex(3.0F, 4.0F)};
        float _Complex x[4] = {__builtin_complex(2.0F, -1.0F), __builtin_complex(1.0F, 2.0F),
                               __builtin_complex(90.0F, 900.0F), __builtin_complex(91.0F, 910.0F)};
        float _Complex b[4] = {__builtin_complex(7.0F, 8.0F), __builtin_complex(9.0F, 10.0F),
                               __builtin_complex(70.0F, 700.0F), __builtin_complex(71.0F, 710.0F)};

        clagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_FLT(crealf(b[0]), 7.0F, 1.0e-5F, "clagtm detect invalid alpha subset b0 real");
        ASSERT_EQ_FLT(cimagf(b[0]), 8.0F, 1.0e-5F, "clagtm detect invalid alpha subset b0 imag");
        ASSERT_EQ_FLT(crealf(b[2]), 70.0F, 1.0e-5F, "clagtm detect invalid alpha subset guard real");
        ASSERT_EQ_FLT(cimagf(b[2]), 700.0F, 1.0e-5F, "clagtm detect invalid alpha subset guard imag");
    }

    TEST_CASE("Subset no-transpose updates only active rows in padded complex block");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        int ldx = 4;
        int ldb = 4;
        float alpha = 1.0F;
        float beta = 0.0F;
        float _Complex dl[1] = {__builtin_complex(5.0F, -1.0F)};
        float _Complex d[2] = {__builtin_complex(1.0F, 2.0F), __builtin_complex(-2.0F, 3.0F)};
        float _Complex du[1] = {__builtin_complex(3.0F, 4.0F)};
        float _Complex x[4] = {__builtin_complex(2.0F, -1.0F), __builtin_complex(1.0F, 2.0F),
                               __builtin_complex(90.0F, 900.0F), __builtin_complex(91.0F, 910.0F)};
        float _Complex b[4] = {__builtin_complex(9.0F, 9.0F), __builtin_complex(8.0F, 8.0F),
                               __builtin_complex(70.0F, 700.0F), __builtin_complex(71.0F, 710.0F)};

        clagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_FLT(crealf(b[0]), -1.0F, 1.0e-5F, "clagtm subset n row0 real");
        ASSERT_EQ_FLT(cimagf(b[0]), 13.0F, 1.0e-5F, "clagtm subset n row0 imag");
        ASSERT_EQ_FLT(crealf(b[1]), 1.0F, 1.0e-5F, "clagtm subset n row1 real");
        ASSERT_EQ_FLT(cimagf(b[1]), -8.0F, 1.0e-5F, "clagtm subset n row1 imag");
        ASSERT_EQ_FLT(crealf(b[2]), 70.0F, 1.0e-5F, "clagtm subset n guard real");
        ASSERT_EQ_FLT(cimagf(b[2]), 700.0F, 1.0e-5F, "clagtm subset n guard imag");
    }

    TEST_CASE("Subset conjugate transpose preserves padded complex rows");
    {
        char trans = 'C';
        int n = 2;
        int nrhs = 1;
        int ldx = 4;
        int ldb = 4;
        float alpha = 1.0F;
        float beta = -1.0F;
        float _Complex dl[1] = {__builtin_complex(5.0F, -1.0F)};
        float _Complex d[2] = {__builtin_complex(1.0F, 2.0F), __builtin_complex(-2.0F, 3.0F)};
        float _Complex du[1] = {__builtin_complex(3.0F, 4.0F)};
        float _Complex x[4] = {__builtin_complex(2.0F, -1.0F), __builtin_complex(1.0F, 2.0F),
                               __builtin_complex(90.0F, 900.0F), __builtin_complex(91.0F, 910.0F)};
        float _Complex b[4] = {__builtin_complex(1.0F, 1.0F), __builtin_complex(2.0F, -2.0F),
                               __builtin_complex(70.0F, 700.0F), __builtin_complex(71.0F, 710.0F)};

        clagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "clagtm subset c row0 real");
        ASSERT_EQ_FLT(cimagf(b[0]), 5.0F, 1.0e-5F, "clagtm subset c row0 imag");
        ASSERT_EQ_FLT(crealf(b[1]), 4.0F, 1.0e-5F, "clagtm subset c row1 real");
        ASSERT_EQ_FLT(cimagf(b[1]), -16.0F, 1.0e-5F, "clagtm subset c row1 imag");
        ASSERT_EQ_FLT(crealf(b[3]), 71.0F, 1.0e-5F, "clagtm subset c guard real");
        ASSERT_EQ_FLT(cimagf(b[3]), 710.0F, 1.0e-5F, "clagtm subset c guard imag");
    }

    TEST_CASE("Subset single-row boundary overwrites only active complex entries");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ldx = 3;
        int ldb = 3;
        float alpha = 1.0F;
        float beta = 0.0F;
        float _Complex d[1] = {__builtin_complex(2.0F, 3.0F)};
        float _Complex x[3] = {__builtin_complex(4.0F, -1.0F), __builtin_complex(90.0F, 900.0F),
                               __builtin_complex(91.0F, 910.0F)};
        float _Complex b[3] = {__builtin_complex(1.0F, 1.0F), __builtin_complex(50.0F, 500.0F),
                               __builtin_complex(51.0F, 510.0F)};

        clagtm_(&trans, &n, &nrhs, &alpha, NULL, d, NULL, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_FLT(crealf(b[0]), 11.0F, 1.0e-5F, "clagtm subset boundary row0 real");
        ASSERT_EQ_FLT(cimagf(b[0]), 10.0F, 1.0e-5F, "clagtm subset boundary row0 imag");
        ASSERT_EQ_FLT(crealf(b[1]), 50.0F, 1.0e-5F, "clagtm subset boundary guard real");
        ASSERT_EQ_FLT(cimagf(b[1]), 500.0F, 1.0e-5F, "clagtm subset boundary guard imag");
    }
}

int main(void) {
    srand(42);
    test_clagtm_basic_v2();
    print_test_summary("clagtm_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
