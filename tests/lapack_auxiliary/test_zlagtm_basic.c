#include "../test_common.h"
extern void zlagtm_(char *trans, int *n, int *nrhs, double *alpha, double _Complex *dl, double _Complex *d,
                    double _Complex *du, double _Complex *x, int *ldx, double *beta, double _Complex *b, int *ldb);

static void test_zlagtm_quick_return(void) {
    TEST_CASE("Quick return leaves data untouched when n is zero");
    {
        char trans = 'N';
        int n = 0;
        int nrhs = 1;
        int ldx = 1;
        int ldb = 1;
        double alpha = 1.0;
        double beta = 0.0;
        double _Complex x[1] = {5.0 + (1.0 * _Complex_I)};
        double _Complex b[1] = {7.0 + (2.0 * _Complex_I)};

        zlagtm_(&trans, &n, &nrhs, &alpha, NULL, NULL, NULL, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_DBL(creal(b[0]), 7.0, 1.0e-12, "zlagtm quick return real");
        ASSERT_EQ_DBL(cimag(b[0]), 2.0, 1.0e-12, "zlagtm quick return imag");
    }
}

static void test_zlagtm_no_transpose_with_zero_beta(void) {
    TEST_CASE("No-transpose path multiplies a complex tridiagonal matrix correctly");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        int ldx = 2;
        int ldb = 2;
        double alpha = 1.0;
        double beta = 0.0;
        double _Complex dl[1] = {5.0 - (1.0 * _Complex_I)};
        double _Complex d[2] = {1.0 + (2.0 * _Complex_I), -2.0 + (3.0 * _Complex_I)};
        double _Complex du[1] = {3.0 + (4.0 * _Complex_I)};
        double _Complex x[2] = {2.0 - (1.0 * _Complex_I), 1.0 + (2.0 * _Complex_I)};
        double _Complex b[2] = {9.0 + (9.0 * _Complex_I), 8.0 + (8.0 * _Complex_I)};

        zlagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_DBL(creal(b[0]), -1.0, 1.0e-12, "zlagtm n row0 real");
        ASSERT_EQ_DBL(cimag(b[0]), 13.0, 1.0e-12, "zlagtm n row0 imag");
        ASSERT_EQ_DBL(creal(b[1]), 1.0, 1.0e-12, "zlagtm n row1 real");
        ASSERT_EQ_DBL(cimag(b[1]), -8.0, 1.0e-12, "zlagtm n row1 imag");
    }
}

static void test_zlagtm_conjugate_transpose_with_negative_beta(void) {
    TEST_CASE("Conjugate-transpose path applies conjugation and beta equals minus one");
    {
        char trans = 'C';
        int n = 2;
        int nrhs = 1;
        int ldx = 2;
        int ldb = 2;
        double alpha = 1.0;
        double beta = -1.0;
        double _Complex dl[1] = {5.0 - (1.0 * _Complex_I)};
        double _Complex d[2] = {1.0 + (2.0 * _Complex_I), -2.0 + (3.0 * _Complex_I)};
        double _Complex du[1] = {3.0 + (4.0 * _Complex_I)};
        double _Complex x[2] = {2.0 - (1.0 * _Complex_I), 1.0 + (2.0 * _Complex_I)};
        double _Complex b[2] = {1.0 + (1.0 * _Complex_I), 2.0 - (2.0 * _Complex_I)};

        zlagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_DBL(creal(b[0]), 2.0, 1.0e-12, "zlagtm c row0 real");
        ASSERT_EQ_DBL(cimag(b[0]), 5.0, 1.0e-12, "zlagtm c row0 imag");
        ASSERT_EQ_DBL(creal(b[1]), 4.0, 1.0e-12, "zlagtm c row1 real");
        ASSERT_EQ_DBL(cimag(b[1]), -16.0, 1.0e-12, "zlagtm c row1 imag");
    }
}

static void test_zlagtm_invalid_scalars_fall_back_to_documented_defaults(void) {
    TEST_CASE("Invalid alpha and beta values behave like alpha equals zero and beta equals one");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ldx = 1;
        int ldb = 1;
        double alpha = 2.0;
        double beta = 2.0;
        double _Complex d[1] = {7.0 + (3.0 * _Complex_I)};
        double _Complex x[1] = {3.0 - (1.0 * _Complex_I)};
        double _Complex b[1] = {11.0 + (4.0 * _Complex_I)};

        zlagtm_(&trans, &n, &nrhs, &alpha, NULL, d, NULL, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_DBL(creal(b[0]), 11.0, 1.0e-12, "zlagtm invalid real");
        ASSERT_EQ_DBL(cimag(b[0]), 4.0, 1.0e-12, "zlagtm invalid imag");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("zlagtm_ basic");
    test_zlagtm_quick_return();
    test_zlagtm_no_transpose_with_zero_beta();
    test_zlagtm_conjugate_transpose_with_negative_beta();
    test_zlagtm_invalid_scalars_fall_back_to_documented_defaults();
    print_test_summary("zlagtm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
