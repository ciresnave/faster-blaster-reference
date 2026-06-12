#include "../test_common.h"

extern void pdgerfs(const char *trans, int *n, int *nrhs, const double *a, int *ia, int *ja, int *desca,
                    const double *af, int *iaf, int *jaf, int *descaf, int *ipiv, const double *b,
                    int *ib, int *jb, int *descb, double *x, int *ix, int *jx, int *descx,
                    double *ferr, double *berr, double *work, int *lwork, int *iwork, int *liwork,
                    int *info);

static void test_pdgerfs_invalid_trans(void) {
    TEST_CASE("pdgerfs: invalid trans is rejected");

    char trans = 'Q';
    int n = 1;
    int nrhs = 1;
    int one = 1;
    int desca[9] = {0};
    int descaf[9] = {0};
    int descb[9] = {0};
    int descx[9] = {0};
    int ipiv[1] = {1};
    int lwork = 1;
    int liwork = 1;
    int info = 123;
    double a[1] = {1.0};
    double af[1] = {1.0};
    double b[1] = {1.0};
    double x[1] = {1.0};
    double ferr[1] = {0.0};
    double berr[1] = {0.0};
    double work[1] = {0.0};
    int iwork[1] = {0};

    pdgerfs(&trans, &n, &nrhs, a, &one, &one, desca, af, &one, &one, descaf, ipiv, b, &one, &one, descb, x,
            &one, &one, descx, ferr, berr, work, &lwork, iwork, &liwork, &info);

    ASSERT_EQ_INT(info, -1, "pdgerfs invalid trans info");
}

static void test_pdgerfs_negative_n(void) {
    TEST_CASE("pdgerfs: negative n is rejected");

    char trans = 'N';
    int n = -1;
    int nrhs = 1;
    int one = 1;
    int desca[9] = {0};
    int descaf[9] = {0};
    int descb[9] = {0};
    int descx[9] = {0};
    int ipiv[1] = {1};
    int lwork = 1;
    int liwork = 1;
    int info = 123;
    double a[1] = {1.0};
    double af[1] = {1.0};
    double b[1] = {1.0};
    double x[1] = {1.0};
    double ferr[1] = {0.0};
    double berr[1] = {0.0};
    double work[1] = {0.0};
    int iwork[1] = {0};

    pdgerfs(&trans, &n, &nrhs, a, &one, &one, desca, af, &one, &one, descaf, ipiv, b, &one, &one, descb, x,
            &one, &one, descx, ferr, berr, work, &lwork, iwork, &liwork, &info);

    ASSERT_EQ_INT(info, -2, "pdgerfs negative n info");
}

static void test_pdgerfs_zero_size_preserves_outputs(void) {
    TEST_CASE("pdgerfs: zero-size quick return preserves outputs");

    char trans = 'N';
    int n = 0;
    int nrhs = 1;
    int one = 1;
    int desca[9] = {0};
    int descaf[9] = {0};
    int descb[9] = {0};
    int descx[9] = {0};
    int ipiv[1] = {0};
    int lwork = 1;
    int liwork = 1;
    int info = 123;
    double a[1] = {0.0};
    double af[1] = {0.0};
    double b[1] = {0.0};
    double x[1] = {7.0};
    double ferr[1] = {1.25};
    double berr[1] = {2.5};
    double work[1] = {0.0};
    int iwork[1] = {0};

    pdgerfs(&trans, &n, &nrhs, a, &one, &one, desca, af, &one, &one, descaf, ipiv, b, &one, &one, descb, x,
            &one, &one, descx, ferr, berr, work, &lwork, iwork, &liwork, &info);

    ASSERT_EQ_INT(info, 0, "pdgerfs zero-size info");
    ASSERT_EQ_DBL(x[0], 7.0, 1.0e-12, "pdgerfs zero-size x");
    ASSERT_EQ_DBL(ferr[0], 1.25, 1.0e-12, "pdgerfs zero-size ferr");
    ASSERT_EQ_DBL(berr[0], 2.5, 1.0e-12, "pdgerfs zero-size berr");
}

static void test_pdgerfs_exact_solution_gives_zero_estimates(void) {
    TEST_CASE("pdgerfs: exact residual gives zero error estimates");

    char trans = 'N';
    int n = 2;
    int nrhs = 1;
    int one = 1;
    int desca[9] = {0};
    int descaf[9] = {0};
    int descb[9] = {0};
    int descx[9] = {0};
    int ipiv[2] = {1, 2};
    int lwork = 6;
    int liwork = 2;
    int info = 123;
    double a[4] = {2.0, 0.0, 0.0, 4.0};
    double af[4] = {2.0, 0.0, 0.0, 4.0};
    double b[2] = {2.0, 4.0};
    double x[2] = {1.0, 1.0};
    double ferr[1] = {-1.0};
    double berr[1] = {-1.0};
    double work[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    int iwork[2] = {0, 0};

    pdgerfs(&trans, &n, &nrhs, a, &one, &one, desca, af, &one, &one, descaf, ipiv, b, &one, &one, descb, x,
            &one, &one, descx, ferr, berr, work, &lwork, iwork, &liwork, &info);

    ASSERT_EQ_INT(info, 0, "pdgerfs exact info");
    ASSERT_EQ_DBL(berr[0], 0.0, 1.0e-12, "pdgerfs exact berr");
    ASSERT_EQ_DBL(ferr[0], 0.0, 1.0e-12, "pdgerfs exact ferr");
}

static void test_pdgerfs_inexact_solution_gives_positive_estimates(void) {
    TEST_CASE("pdgerfs: inexact solution gives positive error estimates");

    char trans = 'N';
    int n = 2;
    int nrhs = 1;
    int one = 1;
    int desca[9] = {0};
    int descaf[9] = {0};
    int descb[9] = {0};
    int descx[9] = {0};
    int ipiv[2] = {1, 2};
    int lwork = 6;
    int liwork = 2;
    int info = 123;
    double a[4] = {2.0, 0.0, 0.0, 4.0};
    double af[4] = {2.0, 0.0, 0.0, 4.0};
    double b[2] = {2.0, 4.0};
    double x[2] = {0.0, 0.0};
    double ferr[1] = {-1.0};
    double berr[1] = {-1.0};
    double work[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    int iwork[2] = {0, 0};

    pdgerfs(&trans, &n, &nrhs, a, &one, &one, desca, af, &one, &one, descaf, ipiv, b, &one, &one, descb, x,
            &one, &one, descx, ferr, berr, work, &lwork, iwork, &liwork, &info);

    ASSERT_EQ_INT(info, 0, "pdgerfs inexact info");
    ASSERT_TRUE(berr[0] > 0.0, "pdgerfs inexact berr positive");
    ASSERT_TRUE(ferr[0] > 0.0, "pdgerfs inexact ferr positive");
}

int main(void) {
    TEST_SUITE("pdgerfs basic");
    reset_test_stats();
    test_pdgerfs_invalid_trans();
    test_pdgerfs_negative_n();
    test_pdgerfs_zero_size_preserves_outputs();
    test_pdgerfs_exact_solution_gives_zero_estimates();
    test_pdgerfs_inexact_solution_gives_positive_estimates();
    print_test_summary("pdgerfs");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}