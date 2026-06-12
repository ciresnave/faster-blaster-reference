/* Deterministic tests for dsyrfsx_. */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

typedef struct {
    char uplo;
    char equed;
    int n;
    int nrhs;
    int lda;
    int ldaf;
    int ldb;
    int ldx;
    double a[1];
    double af[1];
    int ipiv[1];
    double s[1];
    double b[1];
    double x[1];
    double rcond;
    double berr[1];
    int n_err_bnds;
    double err_bnds_norm[1];
    double err_bnds_comp[1];
    int n_params;
    double params[1];
    double work[4];
    int iwork[1];
    int info;
} dsyrfsx_case_t;

static void init_valid_dsyrfsx_case(dsyrfsx_case_t *tc) {
    *tc = (dsyrfsx_case_t){
        .uplo = 'U',
        .equed = 'N',
        .n = 1,
        .nrhs = 1,
        .lda = 1,
        .ldaf = 1,
        .ldb = 1,
        .ldx = 1,
        .a = {4.0},
        .af = {4.0},
        .ipiv = {1},
        .s = {1.0},
        .b = {8.0},
        .x = {2.0},
        .rcond = 0.0,
        .berr = {0.0},
        .n_err_bnds = 1,
        .err_bnds_norm = {0.0},
        .err_bnds_comp = {0.0},
        .n_params = 0,
        .params = {0.0},
        .work = {0.0, 0.0, 0.0, 0.0},
        .iwork = {0},
        .info = -1,
    };
}

static void call_dsyrfsx(dsyrfsx_case_t *tc) {
    dsyrfsx_(&tc->uplo, &tc->equed, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, tc->s, tc->b,
             &tc->ldb, tc->x, &tc->ldx, &tc->rcond, tc->berr, &tc->n_err_bnds, tc->err_bnds_norm,
             tc->err_bnds_comp, &tc->n_params, tc->params, tc->work, tc->iwork, &tc->info);
}

static void test_dsyrfsx_basic(void) {
    TEST_SUITE("dsyrfsx_ basic");

    TEST_CASE("Rejects invalid UPLO");
    {
        dsyrfsx_case_t tc;

        init_valid_dsyrfsx_case(&tc);
        tc.uplo = 'Q';
        call_dsyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -1, "dsyrfsx_ rejects unsupported UPLO");
    }

    TEST_CASE("Rejects invalid EQUED");
    {
        dsyrfsx_case_t tc;

        init_valid_dsyrfsx_case(&tc);
        tc.equed = 'Q';
        call_dsyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -2, "dsyrfsx_ rejects unsupported EQUED");
    }

    TEST_CASE("Rejects negative N");
    {
        dsyrfsx_case_t tc;

        init_valid_dsyrfsx_case(&tc);
        tc.n = -1;
        call_dsyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -3, "dsyrfsx_ rejects negative N");
    }

    TEST_CASE("Rejects negative NRHS");
    {
        dsyrfsx_case_t tc;

        init_valid_dsyrfsx_case(&tc);
        tc.nrhs = -1;
        call_dsyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -4, "dsyrfsx_ rejects negative NRHS");
    }

    TEST_CASE("Rejects short LDA");
    {
        dsyrfsx_case_t tc;

        init_valid_dsyrfsx_case(&tc);
        tc.lda = 0;
        call_dsyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -6, "dsyrfsx_ rejects short LDA");
    }

    TEST_CASE("Rejects short LDAF");
    {
        dsyrfsx_case_t tc;

        init_valid_dsyrfsx_case(&tc);
        tc.ldaf = 0;
        call_dsyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -8, "dsyrfsx_ rejects short LDAF");
    }

    TEST_CASE("Rejects short LDB");
    {
        dsyrfsx_case_t tc;

        init_valid_dsyrfsx_case(&tc);
        tc.ldb = 0;
        tc.x[0] = 123.0;
        call_dsyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -12, "dsyrfsx_ rejects short LDB");
        ASSERT_EQ_DBL(tc.x[0], 123.0, 0.0, "dsyrfsx_ leaves X unchanged on LDB error");
    }

    TEST_CASE("Rejects short LDX");
    {
        dsyrfsx_case_t tc;

        init_valid_dsyrfsx_case(&tc);
        tc.ldx = 0;
        tc.x[0] = -77.0;
        call_dsyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -14, "dsyrfsx_ rejects short LDX");
        ASSERT_EQ_DBL(tc.x[0], -77.0, 0.0, "dsyrfsx_ leaves X unchanged on LDX error");
    }

    TEST_CASE("Quick return sets success defaults");
    {
        dsyrfsx_case_t tc;

        init_valid_dsyrfsx_case(&tc);
        tc.n = 0;
        tc.rcond = -1.0;
        tc.berr[0] = -1.0;
        tc.err_bnds_norm[0] = -1.0;
        tc.err_bnds_comp[0] = -1.0;
        call_dsyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "dsyrfsx_ quick return succeeds");
        ASSERT_EQ_DBL(tc.rcond, 1.0, 0.0, "dsyrfsx_ quick return reports unit RCOND");
        ASSERT_EQ_DBL(tc.berr[0], 0.0, 0.0, "dsyrfsx_ quick return zeroes BERR");
        ASSERT_EQ_DBL(tc.err_bnds_norm[0], 1.0, 0.0, "dsyrfsx_ quick return seeds normwise bound");
        ASSERT_EQ_DBL(tc.err_bnds_comp[0], 1.0, 0.0, "dsyrfsx_ quick return seeds componentwise bound");
    }

    TEST_CASE("Leaves an exact 1x1 solution unchanged");
    {
        dsyrfsx_case_t tc;

        init_valid_dsyrfsx_case(&tc);
        call_dsyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "dsyrfsx_ exact 1x1 succeeds");
        ASSERT_EQ_DBL(tc.x[0], 2.0, 1.0e-12, "dsyrfsx_ preserves the exact solution");
        ASSERT_EQ_DBL(tc.berr[0], 0.0, 1.0e-12, "dsyrfsx_ reports zero backward error for exact solve");
        ASSERT_EQ_DBL(tc.err_bnds_norm[0], 0.0, 1.0e-12, "dsyrfsx_ reports zero normwise bound for exact solve");
        ASSERT_EQ_DBL(tc.err_bnds_comp[0], 0.0, 1.0e-12, "dsyrfsx_ reports zero componentwise bound for exact solve");
    }

    TEST_CASE("Refines an inexact 1x1 solution");
    {
        dsyrfsx_case_t tc;

        init_valid_dsyrfsx_case(&tc);
        tc.x[0] = 1.0;
        call_dsyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "dsyrfsx_ inexact 1x1 succeeds");
        ASSERT_EQ_DBL(tc.x[0], 2.0, 1.0e-12, "dsyrfsx_ applies one refinement step");
        ASSERT_TRUE(tc.berr[0] > 0.0, "dsyrfsx_ reports positive backward error for inexact input");
        ASSERT_TRUE(tc.err_bnds_norm[0] >= 0.0, "dsyrfsx_ reports nonnegative normwise bound");
        ASSERT_TRUE(tc.err_bnds_comp[0] >= 0.0, "dsyrfsx_ reports nonnegative componentwise bound");
    }
}

int main(void) {
    srand(42);
    test_dsyrfsx_basic();
    print_test_summary("dsyrfsx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
