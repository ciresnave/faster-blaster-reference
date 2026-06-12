/* Deterministic tests for ssyrfsx_. */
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
    int ipiv[1];
    float s[1];
    float b[1];
    float x[1];
    float rcond;
    float berr[1];
    int n_err_bnds;
    float err_bnds_norm[1];
    float err_bnds_comp[1];
    int nparams;
    float params[1];
    float work[4];
    int iwork[1];
    int info;
} ssyrfsx_case_t;

static void init_valid_ssyrfsx_case(ssyrfsx_case_t *tc) {
    *tc = (ssyrfsx_case_t){
        .uplo = 'U',
        .equed = 'N',
        .n = 1,
        .nrhs = 1,
        .lda = 1,
        .ldaf = 1,
        .ldb = 1,
        .ldx = 1,
        .a = {4.0F},
        .af = {4.0F},
        .ipiv = {1},
        .s = {1.0F},
        .b = {8.0F},
        .x = {2.0F},
        .rcond = 0.0F,
        .berr = {0.0F},
        .n_err_bnds = 1,
        .err_bnds_norm = {0.0F},
        .err_bnds_comp = {0.0F},
        .nparams = 0,
        .params = {0.0F},
        .work = {0.0F, 0.0F, 0.0F, 0.0F},
        .iwork = {0},
        .info = -1,
    };
}

static void call_ssyrfsx(ssyrfsx_case_t *tc) {
    ssyrfsx_(&tc->uplo, &tc->equed, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, tc->s, tc->b,
             &tc->ldb, tc->x, &tc->ldx, &tc->rcond, tc->berr, &tc->n_err_bnds, tc->err_bnds_norm,
             tc->err_bnds_comp, &tc->nparams, tc->params, tc->work, tc->iwork, &tc->info);
}

static void test_ssyrfsx_basic(void) {
    TEST_SUITE("ssyrfsx_ basic");

    TEST_CASE("Rejects invalid UPLO");
    {
        ssyrfsx_case_t tc;

        init_valid_ssyrfsx_case(&tc);
        tc.uplo = 'Q';
        call_ssyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -1, "ssyrfsx_ rejects unsupported UPLO");
    }

    TEST_CASE("Rejects invalid EQUED");
    {
        ssyrfsx_case_t tc;

        init_valid_ssyrfsx_case(&tc);
        tc.equed = 'Q';
        call_ssyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -2, "ssyrfsx_ rejects unsupported EQUED");
    }

    TEST_CASE("Rejects negative N");
    {
        ssyrfsx_case_t tc;

        init_valid_ssyrfsx_case(&tc);
        tc.n = -1;
        call_ssyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -3, "ssyrfsx_ rejects negative N");
    }

    TEST_CASE("Rejects negative NRHS");
    {
        ssyrfsx_case_t tc;

        init_valid_ssyrfsx_case(&tc);
        tc.nrhs = -1;
        call_ssyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -4, "ssyrfsx_ rejects negative NRHS");
    }

    TEST_CASE("Rejects short LDA");
    {
        ssyrfsx_case_t tc;

        init_valid_ssyrfsx_case(&tc);
        tc.lda = 0;
        call_ssyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -6, "ssyrfsx_ rejects short LDA");
    }

    TEST_CASE("Rejects short LDAF");
    {
        ssyrfsx_case_t tc;

        init_valid_ssyrfsx_case(&tc);
        tc.ldaf = 0;
        call_ssyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -8, "ssyrfsx_ rejects short LDAF");
    }

    TEST_CASE("Rejects short LDB");
    {
        ssyrfsx_case_t tc;

        init_valid_ssyrfsx_case(&tc);
        tc.ldb = 0;
        tc.x[0] = 123.0F;
        call_ssyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -12, "ssyrfsx_ rejects short LDB");
        ASSERT_EQ_FLT(tc.x[0], 123.0F, 0.0F, "ssyrfsx_ leaves X unchanged on LDB error");
    }

    TEST_CASE("Rejects short LDX");
    {
        ssyrfsx_case_t tc;

        init_valid_ssyrfsx_case(&tc);
        tc.ldx = 0;
        tc.x[0] = -77.0F;
        call_ssyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -14, "ssyrfsx_ rejects short LDX");
        ASSERT_EQ_FLT(tc.x[0], -77.0F, 0.0F, "ssyrfsx_ leaves X unchanged on LDX error");
    }

    TEST_CASE("Quick return sets success defaults");
    {
        ssyrfsx_case_t tc;

        init_valid_ssyrfsx_case(&tc);
        tc.n = 0;
        tc.rcond = -1.0F;
        tc.berr[0] = -1.0F;
        tc.err_bnds_norm[0] = -1.0F;
        tc.err_bnds_comp[0] = -1.0F;
        call_ssyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "ssyrfsx_ quick return succeeds");
        ASSERT_EQ_FLT(tc.rcond, 1.0F, 0.0F, "ssyrfsx_ quick return reports unit RCOND");
        ASSERT_EQ_FLT(tc.berr[0], 0.0F, 0.0F, "ssyrfsx_ quick return zeroes BERR");
        ASSERT_EQ_FLT(tc.err_bnds_norm[0], 1.0F, 0.0F, "ssyrfsx_ quick return seeds normwise bound");
        ASSERT_EQ_FLT(tc.err_bnds_comp[0], 1.0F, 0.0F, "ssyrfsx_ quick return seeds componentwise bound");
    }

    TEST_CASE("Leaves an exact 1x1 solution unchanged");
    {
        ssyrfsx_case_t tc;

        init_valid_ssyrfsx_case(&tc);
        call_ssyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "ssyrfsx_ exact 1x1 succeeds");
        ASSERT_EQ_FLT(tc.x[0], 2.0F, 1.0e-6F, "ssyrfsx_ preserves the exact solution");
        ASSERT_EQ_FLT(tc.berr[0], 0.0F, 1.0e-6F, "ssyrfsx_ reports zero backward error for exact solve");
        ASSERT_EQ_FLT(tc.err_bnds_norm[0], 0.0F, 1.0e-6F, "ssyrfsx_ reports zero normwise bound for exact solve");
        ASSERT_EQ_FLT(tc.err_bnds_comp[0], 0.0F, 1.0e-6F, "ssyrfsx_ reports zero componentwise bound for exact solve");
    }

    TEST_CASE("Refines an inexact 1x1 solution");
    {
        ssyrfsx_case_t tc;

        init_valid_ssyrfsx_case(&tc);
        tc.x[0] = 1.0F;
        call_ssyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "ssyrfsx_ inexact 1x1 succeeds");
        ASSERT_EQ_FLT(tc.x[0], 2.0F, 1.0e-6F, "ssyrfsx_ applies one refinement step");
        ASSERT_TRUE(tc.berr[0] > 0.0F, "ssyrfsx_ reports positive backward error for inexact input");
        ASSERT_TRUE(tc.err_bnds_norm[0] >= 0.0F, "ssyrfsx_ reports nonnegative normwise bound");
        ASSERT_TRUE(tc.err_bnds_comp[0] >= 0.0F, "ssyrfsx_ reports nonnegative componentwise bound");
    }
}

int main(void) {
    srand(42);
    test_ssyrfsx_basic();
    print_test_summary("ssyrfsx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
