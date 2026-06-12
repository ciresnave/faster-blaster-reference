/* Deterministic tests for dgerfsx_. */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

typedef struct {
    char trans;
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
    double r[1];
    double c[1];
    double b[1];
    double x[1];
    double rcond;
    double berr[1];
    int n_err_bnds;
    double err_bnds_norm[1];
    double err_bnds_comp[1];
    int nparams;
    double params[1];
    double work[1];
    int iwork[1];
    int info;
} dgerfsx_case_t;

static void init_valid_dgerfsx_case(dgerfsx_case_t *tc) {
    *tc = (dgerfsx_case_t){
        .trans = 'N',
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
        .r = {1.0},
        .c = {1.0},
        .b = {8.0},
        .x = {2.0},
        .rcond = 0.0,
        .berr = {0.0},
        .n_err_bnds = 1,
        .err_bnds_norm = {0.0},
        .err_bnds_comp = {0.0},
        .nparams = 0,
        .params = {0.0},
        .work = {0.0},
        .iwork = {0},
        .info = -1,
    };
}

static void call_dgerfsx(dgerfsx_case_t *tc) {
    dgerfsx_(&tc->trans, &tc->equed, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, tc->r, tc->c,
             tc->b, &tc->ldb, tc->x, &tc->ldx, &tc->rcond, tc->berr, &tc->n_err_bnds, tc->err_bnds_norm,
             tc->err_bnds_comp, &tc->nparams, tc->params, tc->work, tc->iwork, &tc->info);
}

static void test_dgerfsx_basic(void) {
    TEST_SUITE("dgerfsx_ basic");

    TEST_CASE("Rejects invalid TRANS");
    {
        dgerfsx_case_t tc;

        init_valid_dgerfsx_case(&tc);
        tc.trans = 'Q';
        call_dgerfsx(&tc);

        ASSERT_EQ_INT(tc.info, -1, "dgerfsx_ rejects unsupported TRANS");
    }

    TEST_CASE("Rejects invalid EQUED");
    {
        dgerfsx_case_t tc;

        init_valid_dgerfsx_case(&tc);
        tc.equed = 'Q';
        call_dgerfsx(&tc);

        ASSERT_EQ_INT(tc.info, -2, "dgerfsx_ rejects unsupported EQUED");
    }

    TEST_CASE("Rejects negative N");
    {
        dgerfsx_case_t tc;

        init_valid_dgerfsx_case(&tc);
        tc.n = -1;
        call_dgerfsx(&tc);

        ASSERT_EQ_INT(tc.info, -3, "dgerfsx_ rejects negative N");
    }

    TEST_CASE("Rejects negative NRHS");
    {
        dgerfsx_case_t tc;

        init_valid_dgerfsx_case(&tc);
        tc.nrhs = -1;
        call_dgerfsx(&tc);

        ASSERT_EQ_INT(tc.info, -4, "dgerfsx_ rejects negative NRHS");
    }

    TEST_CASE("Rejects short LDA");
    {
        dgerfsx_case_t tc;

        init_valid_dgerfsx_case(&tc);
        tc.lda = 0;
        call_dgerfsx(&tc);

        ASSERT_EQ_INT(tc.info, -6, "dgerfsx_ rejects short LDA");
    }

    TEST_CASE("Rejects short LDAF");
    {
        dgerfsx_case_t tc;

        init_valid_dgerfsx_case(&tc);
        tc.ldaf = 0;
        call_dgerfsx(&tc);

        ASSERT_EQ_INT(tc.info, -8, "dgerfsx_ rejects short LDAF");
    }

    TEST_CASE("Rejects short LDB");
    {
        dgerfsx_case_t tc;

        init_valid_dgerfsx_case(&tc);
        tc.ldb = 0;
        tc.x[0] = 123.0;
        call_dgerfsx(&tc);

        ASSERT_EQ_INT(tc.info, -13, "dgerfsx_ rejects short LDB");
        ASSERT_EQ_DBL(tc.x[0], 123.0, 0.0, "dgerfsx_ leaves X unchanged on LDB error");
    }

    TEST_CASE("Rejects short LDX");
    {
        dgerfsx_case_t tc;

        init_valid_dgerfsx_case(&tc);
        tc.ldx = 0;
        tc.x[0] = -77.0;
        call_dgerfsx(&tc);

        ASSERT_EQ_INT(tc.info, -15, "dgerfsx_ rejects short LDX");
        ASSERT_EQ_DBL(tc.x[0], -77.0, 0.0, "dgerfsx_ leaves X unchanged on LDX error");
    }

    TEST_CASE("Quick return sets success defaults");
    {
        dgerfsx_case_t tc;

        init_valid_dgerfsx_case(&tc);
        tc.n = 0;
        tc.rcond = -1.0;
        tc.berr[0] = -1.0;
        tc.err_bnds_norm[0] = -1.0;
        tc.err_bnds_comp[0] = -1.0;
        call_dgerfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "dgerfsx_ quick return succeeds");
        ASSERT_EQ_DBL(tc.rcond, 1.0, 0.0, "dgerfsx_ quick return reports unit RCOND");
        ASSERT_EQ_DBL(tc.berr[0], 0.0, 0.0, "dgerfsx_ quick return zeroes BERR");
        ASSERT_EQ_DBL(tc.err_bnds_norm[0], 1.0, 0.0, "dgerfsx_ quick return seeds normwise bound");
        ASSERT_EQ_DBL(tc.err_bnds_comp[0], 1.0, 0.0, "dgerfsx_ quick return seeds componentwise bound");
    }

    TEST_CASE("Leaves an exact 1x1 solution unchanged");
    {
        dgerfsx_case_t tc;

        init_valid_dgerfsx_case(&tc);
        call_dgerfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "dgerfsx_ exact 1x1 succeeds");
        ASSERT_EQ_DBL(tc.x[0], 2.0, 1.0e-12, "dgerfsx_ preserves the exact solution");
        ASSERT_EQ_DBL(tc.berr[0], 0.0, 1.0e-12, "dgerfsx_ reports zero backward error for exact solve");
        ASSERT_EQ_DBL(tc.err_bnds_norm[0], 0.0, 1.0e-12, "dgerfsx_ reports zero normwise bound for exact solve");
        ASSERT_EQ_DBL(tc.err_bnds_comp[0], 0.0, 1.0e-12, "dgerfsx_ reports zero componentwise bound for exact solve");
    }

    TEST_CASE("Refines an inexact 1x1 solution");
    {
        dgerfsx_case_t tc;

        init_valid_dgerfsx_case(&tc);
        tc.x[0] = 1.0;
        call_dgerfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "dgerfsx_ inexact 1x1 succeeds");
        ASSERT_EQ_DBL(tc.x[0], 2.0, 1.0e-12, "dgerfsx_ applies one refinement step");
        ASSERT_TRUE(tc.berr[0] > 0.0, "dgerfsx_ reports positive backward error for inexact input");
        ASSERT_TRUE(tc.err_bnds_norm[0] >= 0.0, "dgerfsx_ reports nonnegative normwise bound");
        ASSERT_TRUE(tc.err_bnds_comp[0] >= 0.0, "dgerfsx_ reports nonnegative componentwise bound");
    }
}

int main(void) {
    srand(42);
    test_dgerfsx_basic();
    print_test_summary("dgerfsx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
