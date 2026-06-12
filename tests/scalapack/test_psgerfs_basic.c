#include "../test_common.h"

extern void psgerfs(const char *trans, int *n, int *nrhs, const float *a, int *ia, int *ja, int *desca,
                    const float *af, int *iaf, int *jaf, int *descaf, int *ipiv, const float *b,
                    int *ib, int *jb, int *descb, float *x, int *ix, int *jx, int *descx,
                    float *ferr, float *berr, float *work, int *lwork, int *iwork, int *liwork,
                    int *info);

static void test_psgerfs_invalid_trans(void) {
    TEST_CASE("psgerfs: invalid trans is rejected");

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
    float a[1] = {1.0f};
    float af[1] = {1.0f};
    float b[1] = {1.0f};
    float x[1] = {1.0f};
    float ferr[1] = {0.0f};
    float berr[1] = {0.0f};
    float work[1] = {0.0f};
    int iwork[1] = {0};

    psgerfs(&trans, &n, &nrhs, a, &one, &one, desca, af, &one, &one, descaf, ipiv, b, &one, &one, descb, x,
            &one, &one, descx, ferr, berr, work, &lwork, iwork, &liwork, &info);

    ASSERT_EQ_INT(info, -1, "psgerfs invalid trans info");
}

static void test_psgerfs_negative_n(void) {
    TEST_CASE("psgerfs: negative n is rejected");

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
    float a[1] = {1.0f};
    float af[1] = {1.0f};
    float b[1] = {1.0f};
    float x[1] = {1.0f};
    float ferr[1] = {0.0f};
    float berr[1] = {0.0f};
    float work[1] = {0.0f};
    int iwork[1] = {0};

    psgerfs(&trans, &n, &nrhs, a, &one, &one, desca, af, &one, &one, descaf, ipiv, b, &one, &one, descb, x,
            &one, &one, descx, ferr, berr, work, &lwork, iwork, &liwork, &info);

    ASSERT_EQ_INT(info, -2, "psgerfs negative n info");
}

static void test_psgerfs_zero_size_preserves_outputs(void) {
    TEST_CASE("psgerfs: zero-size quick return preserves outputs");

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
    float a[1] = {0.0f};
    float af[1] = {0.0f};
    float b[1] = {0.0f};
    float x[1] = {7.0f};
    float ferr[1] = {1.25f};
    float berr[1] = {2.5f};
    float work[1] = {0.0f};
    int iwork[1] = {0};

    psgerfs(&trans, &n, &nrhs, a, &one, &one, desca, af, &one, &one, descaf, ipiv, b, &one, &one, descb, x,
            &one, &one, descx, ferr, berr, work, &lwork, iwork, &liwork, &info);

    ASSERT_EQ_INT(info, 0, "psgerfs zero-size info");
    ASSERT_EQ_FLT(x[0], 7.0f, 1.0e-6f, "psgerfs zero-size x");
    ASSERT_EQ_FLT(ferr[0], 1.25f, 1.0e-6f, "psgerfs zero-size ferr");
    ASSERT_EQ_FLT(berr[0], 2.5f, 1.0e-6f, "psgerfs zero-size berr");
}

static void test_psgerfs_exact_solution_gives_zero_estimates(void) {
    TEST_CASE("psgerfs: exact residual gives zero error estimates");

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
    float a[4] = {2.0f, 0.0f, 0.0f, 4.0f};
    float af[4] = {2.0f, 0.0f, 0.0f, 4.0f};
    float b[2] = {2.0f, 4.0f};
    float x[2] = {1.0f, 1.0f};
    float ferr[1] = {-1.0f};
    float berr[1] = {-1.0f};
    float work[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    int iwork[2] = {0, 0};

    psgerfs(&trans, &n, &nrhs, a, &one, &one, desca, af, &one, &one, descaf, ipiv, b, &one, &one, descb, x,
            &one, &one, descx, ferr, berr, work, &lwork, iwork, &liwork, &info);

    ASSERT_EQ_INT(info, 0, "psgerfs exact info");
    ASSERT_EQ_FLT(berr[0], 0.0f, 1.0e-5f, "psgerfs exact berr");
    ASSERT_EQ_FLT(ferr[0], 0.0f, 1.0e-5f, "psgerfs exact ferr");
}

static void test_psgerfs_inexact_solution_gives_positive_estimates(void) {
    TEST_CASE("psgerfs: inexact solution gives positive error estimates");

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
    float a[4] = {2.0f, 0.0f, 0.0f, 4.0f};
    float af[4] = {2.0f, 0.0f, 0.0f, 4.0f};
    float b[2] = {2.0f, 4.0f};
    float x[2] = {0.0f, 0.0f};
    float ferr[1] = {-1.0f};
    float berr[1] = {-1.0f};
    float work[6] = {0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f};
    int iwork[2] = {0, 0};

    psgerfs(&trans, &n, &nrhs, a, &one, &one, desca, af, &one, &one, descaf, ipiv, b, &one, &one, descb, x,
            &one, &one, descx, ferr, berr, work, &lwork, iwork, &liwork, &info);

    ASSERT_EQ_INT(info, 0, "psgerfs inexact info");
    ASSERT_TRUE(berr[0] > 0.0f, "psgerfs inexact berr positive");
    ASSERT_TRUE(ferr[0] > 0.0f, "psgerfs inexact ferr positive");
}

int main(void) {
    TEST_SUITE("psgerfs basic");
    reset_test_stats();
    test_psgerfs_invalid_trans();
    test_psgerfs_negative_n();
    test_psgerfs_zero_size_preserves_outputs();
    test_psgerfs_exact_solution_gives_zero_estimates();
    test_psgerfs_inexact_solution_gives_positive_estimates();
    print_test_summary("psgerfs");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}