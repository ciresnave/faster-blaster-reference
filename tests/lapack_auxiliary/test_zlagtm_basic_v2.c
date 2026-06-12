#include "../test_common.h"

extern void zlagtm_(char *trans, int *n, int *nrhs, double *alpha, double _Complex *dl, double _Complex *d,
                    double _Complex *du, double _Complex *x, int *ldx, double *beta, double _Complex *b, int *ldb);

static void test_zlagtm_basic_v2(void) {
    TEST_SUITE("zlagtm_ basic v2");

    TEST_CASE("Detects invalid alpha in subset block and preserves padded B");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        int ldx = 4;
        int ldb = 4;
        double alpha = 2.0;
        double beta = 1.0;
        double _Complex dl[1] = {__builtin_complex(5.0, -1.0)};
        double _Complex d[2] = {__builtin_complex(1.0, 2.0), __builtin_complex(-2.0, 3.0)};
        double _Complex du[1] = {__builtin_complex(3.0, 4.0)};
        double _Complex x[4] = {__builtin_complex(2.0, -1.0), __builtin_complex(1.0, 2.0),
                                __builtin_complex(90.0, 900.0), __builtin_complex(91.0, 910.0)};
        double _Complex b[4] = {__builtin_complex(7.0, 8.0), __builtin_complex(9.0, 10.0),
                                __builtin_complex(70.0, 700.0), __builtin_complex(71.0, 710.0)};

        zlagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_DBL(creal(b[0]), 7.0, 1.0e-12, "zlagtm detect invalid alpha subset b0 real");
        ASSERT_EQ_DBL(cimag(b[0]), 8.0, 1.0e-12, "zlagtm detect invalid alpha subset b0 imag");
        ASSERT_EQ_DBL(creal(b[2]), 70.0, 1.0e-12, "zlagtm detect invalid alpha subset guard real");
        ASSERT_EQ_DBL(cimag(b[2]), 700.0, 1.0e-12, "zlagtm detect invalid alpha subset guard imag");
    }

    TEST_CASE("Subset no-transpose updates only active rows in padded complex block");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        int ldx = 4;
        int ldb = 4;
        double alpha = 1.0;
        double beta = 0.0;
        double _Complex dl[1] = {__builtin_complex(5.0, -1.0)};
        double _Complex d[2] = {__builtin_complex(1.0, 2.0), __builtin_complex(-2.0, 3.0)};
        double _Complex du[1] = {__builtin_complex(3.0, 4.0)};
        double _Complex x[4] = {__builtin_complex(2.0, -1.0), __builtin_complex(1.0, 2.0),
                                __builtin_complex(90.0, 900.0), __builtin_complex(91.0, 910.0)};
        double _Complex b[4] = {__builtin_complex(9.0, 9.0), __builtin_complex(8.0, 8.0),
                                __builtin_complex(70.0, 700.0), __builtin_complex(71.0, 710.0)};

        zlagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_DBL(creal(b[0]), -1.0, 1.0e-12, "zlagtm subset n row0 real");
        ASSERT_EQ_DBL(cimag(b[0]), 13.0, 1.0e-12, "zlagtm subset n row0 imag");
        ASSERT_EQ_DBL(creal(b[1]), 1.0, 1.0e-12, "zlagtm subset n row1 real");
        ASSERT_EQ_DBL(cimag(b[1]), -8.0, 1.0e-12, "zlagtm subset n row1 imag");
        ASSERT_EQ_DBL(creal(b[2]), 70.0, 1.0e-12, "zlagtm subset n guard real");
        ASSERT_EQ_DBL(cimag(b[2]), 700.0, 1.0e-12, "zlagtm subset n guard imag");
    }

    TEST_CASE("Subset conjugate transpose preserves padded complex rows");
    {
        char trans = 'C';
        int n = 2;
        int nrhs = 1;
        int ldx = 4;
        int ldb = 4;
        double alpha = 1.0;
        double beta = -1.0;
        double _Complex dl[1] = {__builtin_complex(5.0, -1.0)};
        double _Complex d[2] = {__builtin_complex(1.0, 2.0), __builtin_complex(-2.0, 3.0)};
        double _Complex du[1] = {__builtin_complex(3.0, 4.0)};
        double _Complex x[4] = {__builtin_complex(2.0, -1.0), __builtin_complex(1.0, 2.0),
                                __builtin_complex(90.0, 900.0), __builtin_complex(91.0, 910.0)};
        double _Complex b[4] = {__builtin_complex(1.0, 1.0), __builtin_complex(2.0, -2.0),
                                __builtin_complex(70.0, 700.0), __builtin_complex(71.0, 710.0)};

        zlagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "zlagtm subset c row0 real");
        ASSERT_EQ_DBL(cimag(b[0]), 5.0, 1.0e-12, "zlagtm subset c row0 imag");
        ASSERT_EQ_DBL(creal(b[1]), 4.0, 1.0e-12, "zlagtm subset c row1 real");
        ASSERT_EQ_DBL(cimag(b[1]), -16.0, 1.0e-12, "zlagtm subset c row1 imag");
        ASSERT_EQ_DBL(creal(b[3]), 71.0, 1.0e-12, "zlagtm subset c guard real");
        ASSERT_EQ_DBL(cimag(b[3]), 710.0, 1.0e-12, "zlagtm subset c guard imag");
    }

    TEST_CASE("Subset single-row boundary overwrites only active complex entries");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ldx = 3;
        int ldb = 3;
        double alpha = 1.0;
        double beta = 0.0;
        double _Complex d[1] = {__builtin_complex(2.0, 3.0)};
        double _Complex x[3] = {__builtin_complex(4.0, -1.0), __builtin_complex(90.0, 900.0),
                                __builtin_complex(91.0, 910.0)};
        double _Complex b[3] = {__builtin_complex(1.0, 1.0), __builtin_complex(50.0, 500.0),
                                __builtin_complex(51.0, 510.0)};

        zlagtm_(&trans, &n, &nrhs, &alpha, NULL, d, NULL, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_DBL(creal(b[0]), 11.0, 1.0e-12, "zlagtm subset boundary row0 real");
        ASSERT_EQ_DBL(cimag(b[0]), 10.0, 1.0e-12, "zlagtm subset boundary row0 imag");
        ASSERT_EQ_DBL(creal(b[1]), 50.0, 1.0e-12, "zlagtm subset boundary guard real");
        ASSERT_EQ_DBL(cimag(b[1]), 500.0, 1.0e-12, "zlagtm subset boundary guard imag");
    }
}

int main(void) {
    srand(42);
    test_zlagtm_basic_v2();
    print_test_summary("zlagtm_ basic v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
