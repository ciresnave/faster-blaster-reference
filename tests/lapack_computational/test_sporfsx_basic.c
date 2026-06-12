/* Deterministic tests for sporfsx_. */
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
    float a[1];
    float af[1];
    float s[1];
    float b[1];
    float x[1];
    float rcond;
    float berr[1];
    int n_err_bnds;
    float err_bnds_norm[1];
    float err_bnds_comp[1];
    int n_params;
    float params[1];
    float work[4];
    int iwork[1];
    int info;
} sporfsx_case_t;

static void init_valid_sporfsx_case(sporfsx_case_t *tc) {
    *tc = (sporfsx_case_t){
        .uplo = 'L',
        .equed = 'N',
        .n = 1,
        .nrhs = 1,
        .lda = 1,
        .ldaf = 1,
        .ldb = 1,
        .ldx = 1,
        .a = {4.0F},
        .af = {2.0F},
        .s = {1.0F},
        .b = {8.0F},
        .x = {2.0F},
        .rcond = 0.0F,
        .berr = {0.0F},
        .n_err_bnds = 1,
        .err_bnds_norm = {0.0F},
        .err_bnds_comp = {0.0F},
        .n_params = 0,
        .params = {0.0F},
        .work = {0.0F, 0.0F, 0.0F, 0.0F},
        .iwork = {0},
        .info = -1,
    };
}

static void call_sporfsx(sporfsx_case_t *tc) {
    sporfsx_(&tc->uplo, &tc->equed, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->s, tc->b, &tc->ldb,
             tc->x, &tc->ldx, &tc->rcond, tc->berr, &tc->n_err_bnds, tc->err_bnds_norm, tc->err_bnds_comp,
             &tc->n_params, tc->params, tc->work, tc->iwork, &tc->info);
}

static void test_sporfsx_basic(void) {
    TEST_SUITE("sporfsx_ basic");

    TEST_CASE("Rejects invalid UPLO");
    {
        sporfsx_case_t tc;

        init_valid_sporfsx_case(&tc);
        tc.uplo = 'Q';
        call_sporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -1, "sporfsx_ rejects unsupported UPLO");
    }

    TEST_CASE("Rejects invalid EQUED");
    {
        sporfsx_case_t tc;

        init_valid_sporfsx_case(&tc);
        tc.equed = 'Q';
        call_sporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -2, "sporfsx_ rejects unsupported EQUED");
    }

    TEST_CASE("Rejects negative N");
    {
        sporfsx_case_t tc;

        init_valid_sporfsx_case(&tc);
        tc.n = -1;
        call_sporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -3, "sporfsx_ rejects negative N");
    }

    TEST_CASE("Rejects negative NRHS");
    {
        sporfsx_case_t tc;

        init_valid_sporfsx_case(&tc);
        tc.nrhs = -1;
        call_sporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -4, "sporfsx_ rejects negative NRHS");
    }

    TEST_CASE("Rejects short LDA");
    {
        sporfsx_case_t tc;

        init_valid_sporfsx_case(&tc);
        tc.lda = 0;
        call_sporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -6, "sporfsx_ rejects short LDA");
    }

    TEST_CASE("Rejects short LDAF");
    {
        sporfsx_case_t tc;

        init_valid_sporfsx_case(&tc);
        tc.ldaf = 0;
        call_sporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -8, "sporfsx_ rejects short LDAF");
    }

    TEST_CASE("Rejects short LDB");
    {
        sporfsx_case_t tc;

        init_valid_sporfsx_case(&tc);
        tc.ldb = 0;
        tc.x[0] = 123.0F;
        call_sporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -11, "sporfsx_ rejects short LDB");
        ASSERT_EQ_FLT(tc.x[0], 123.0F, 0.0F, "sporfsx_ leaves X unchanged on LDB error");
    }

    TEST_CASE("Rejects short LDX");
    {
        sporfsx_case_t tc;

        init_valid_sporfsx_case(&tc);
        tc.ldx = 0;
        tc.x[0] = -77.0F;
        call_sporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -13, "sporfsx_ rejects short LDX");
        ASSERT_EQ_FLT(tc.x[0], -77.0F, 0.0F, "sporfsx_ leaves X unchanged on LDX error");
    }

    TEST_CASE("Quick return sets success defaults");
    {
        sporfsx_case_t tc;

        init_valid_sporfsx_case(&tc);
        tc.n = 0;
        tc.rcond = -1.0F;
        tc.berr[0] = -1.0F;
        tc.err_bnds_norm[0] = -1.0F;
        tc.err_bnds_comp[0] = -1.0F;
        call_sporfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "sporfsx_ quick return succeeds");
        ASSERT_EQ_FLT(tc.rcond, 1.0F, 0.0F, "sporfsx_ quick return reports unit RCOND");
        ASSERT_EQ_FLT(tc.berr[0], 0.0F, 0.0F, "sporfsx_ quick return zeroes BERR");
        ASSERT_EQ_FLT(tc.err_bnds_norm[0], 1.0F, 0.0F, "sporfsx_ quick return seeds normwise bound");
        ASSERT_EQ_FLT(tc.err_bnds_comp[0], 1.0F, 0.0F, "sporfsx_ quick return seeds componentwise bound");
    }

    TEST_CASE("Leaves an exact 1x1 solution unchanged");
    {
        sporfsx_case_t tc;

        init_valid_sporfsx_case(&tc);
        call_sporfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "sporfsx_ exact 1x1 succeeds");
        ASSERT_EQ_FLT(tc.x[0], 2.0F, 1.0e-6F, "sporfsx_ preserves the exact solution");
        ASSERT_EQ_FLT(tc.berr[0], 0.0F, 1.0e-6F, "sporfsx_ reports zero backward error for exact solve");
        ASSERT_EQ_FLT(tc.err_bnds_norm[0], 0.0F, 1.0e-6F, "sporfsx_ reports zero normwise bound for exact solve");
        ASSERT_EQ_FLT(tc.err_bnds_comp[0], 0.0F, 1.0e-6F, "sporfsx_ reports zero componentwise bound for exact solve");
    }

    TEST_CASE("Refines an inexact 1x1 solution");
    {
        sporfsx_case_t tc;

        init_valid_sporfsx_case(&tc);
        tc.x[0] = 1.0F;
        call_sporfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "sporfsx_ inexact 1x1 succeeds");
        ASSERT_EQ_FLT(tc.x[0], 2.0F, 1.0e-6F, "sporfsx_ applies one refinement step");
        ASSERT_TRUE(tc.berr[0] > 0.0F, "sporfsx_ reports positive backward error for inexact input");
        ASSERT_TRUE(tc.err_bnds_norm[0] >= 0.0F, "sporfsx_ reports nonnegative normwise bound");
        ASSERT_TRUE(tc.err_bnds_comp[0] >= 0.0F, "sporfsx_ reports nonnegative componentwise bound");
    }
}

int main(void) {
    srand(42);
    test_sporfsx_basic();
    print_test_summary("sporfsx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
