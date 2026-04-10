#include "../test_common.h"
extern void dlagtm_(char *trans, int *n, int *nrhs, double *alpha, double *dl, double *d, double *du, double *x,
                    int *ldx, double *beta, double *b, int *ldb);

static void test_dlagtm_quick_return(void) {
    TEST_CASE("Quick return leaves data untouched when n is zero");
    {
        char trans = 'N';
        int n = 0;
        int nrhs = 1;
        int ldx = 1;
        int ldb = 1;
        double alpha = 1.0;
        double beta = 0.0;
        double x[1] = {5.0};
        double b[1] = {7.0};

        dlagtm_(&trans, &n, &nrhs, &alpha, NULL, NULL, NULL, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_DBL(b[0], 7.0, 1.0e-12, "dlagtm quick return b0");
    }
}

static void test_dlagtm_no_transpose_with_zero_beta(void) {
    TEST_CASE("No-transpose path overwrites B when beta is zero and respects leading dimensions");
    {
        char trans = 'N';
        int n = 3;
        int nrhs = 2;
        int ldx = 4;
        int ldb = 4;
        double alpha = 1.0;
        double beta = 0.0;
        double dl[2] = {10.0, 20.0};
        double d[3] = {1.0, 2.0, 3.0};
        double du[2] = {4.0, 5.0};
        double x[8] = {1.0, 2.0, 3.0, 99.0, 4.0, 5.0, 6.0, 88.0};
        double b[8] = {111.0, 112.0, 113.0, 777.0, 121.0, 122.0, 123.0, 888.0};

        dlagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_DBL(b[0], 9.0, 1.0e-12, "dlagtm n col0 row0");
        ASSERT_EQ_DBL(b[1], 29.0, 1.0e-12, "dlagtm n col0 row1");
        ASSERT_EQ_DBL(b[2], 49.0, 1.0e-12, "dlagtm n col0 row2");
        ASSERT_EQ_DBL(b[4], 24.0, 1.0e-12, "dlagtm n col1 row0");
        ASSERT_EQ_DBL(b[5], 80.0, 1.0e-12, "dlagtm n col1 row1");
        ASSERT_EQ_DBL(b[6], 118.0, 1.0e-12, "dlagtm n col1 row2");
        ASSERT_EQ_DBL(b[3], 777.0, 1.0e-12, "dlagtm gap0");
        ASSERT_EQ_DBL(b[7], 888.0, 1.0e-12, "dlagtm gap1");
    }
}

static void test_dlagtm_transpose_with_negative_alpha(void) {
    TEST_CASE("Transpose path supports alpha equals minus one");
    {
        char trans = 'T';
        int n = 3;
        int nrhs = 1;
        int ldx = 3;
        int ldb = 3;
        double alpha = -1.0;
        double beta = 1.0;
        double dl[2] = {10.0, 20.0};
        double d[3] = {1.0, 2.0, 3.0};
        double du[2] = {4.0, 5.0};
        double x[3] = {1.0, 2.0, 3.0};
        double b[3] = {1.0, 2.0, 3.0};

        dlagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_DBL(b[0], -20.0, 1.0e-12, "dlagtm t row0");
        ASSERT_EQ_DBL(b[1], -66.0, 1.0e-12, "dlagtm t row1");
        ASSERT_EQ_DBL(b[2], -16.0, 1.0e-12, "dlagtm t row2");
    }
}

static void test_dlagtm_invalid_scalars_fall_back_to_documented_defaults(void) {
    TEST_CASE("Invalid alpha and beta values behave like alpha equals zero and beta equals one");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ldx = 1;
        int ldb = 1;
        double alpha = 2.0;
        double beta = 5.0;
        double d[1] = {7.0};
        double x[1] = {3.0};
        double b[1] = {11.0};

        dlagtm_(&trans, &n, &nrhs, &alpha, NULL, d, NULL, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_DBL(b[0], 11.0, 1.0e-12, "dlagtm invalid scalars b0");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("dlagtm_ basic");
    test_dlagtm_quick_return();
    test_dlagtm_no_transpose_with_zero_beta();
    test_dlagtm_transpose_with_negative_alpha();
    test_dlagtm_invalid_scalars_fall_back_to_documented_defaults();
    print_test_summary("dlagtm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
