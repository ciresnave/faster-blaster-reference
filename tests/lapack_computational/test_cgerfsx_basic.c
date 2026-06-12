/* Deterministic tests for cgerfsx_. */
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
    float _Complex a[1];
    float _Complex af[1];
    int ipiv[1];
    float r[1];
    float c[1];
    float _Complex b[1];
    float _Complex x[1];
    float rcond;
    float berr[1];
    int n_err_bnds;
    float err_bnds_norm[1];
    float err_bnds_comp[1];
    int nparams;
    float params[1];
    float _Complex work[1];
    float rwork[1];
    int info;
} cgerfsx_case_t;

static float _Complex make_cgerfsx_complex(float real_part, float imag_part) {
    float _Complex value = 0.0F;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static float cgerfsx_real(float _Complex value) {
    return __real__ value;
}

static float cgerfsx_imag(float _Complex value) {
    return __imag__ value;
}

static void init_valid_cgerfsx_case(cgerfsx_case_t *tc) {
    *tc = (cgerfsx_case_t){
        .trans = 'N',
        .equed = 'N',
        .n = 1,
        .nrhs = 1,
        .lda = 1,
        .ldaf = 1,
        .ldb = 1,
        .ldx = 1,
        .a = {make_cgerfsx_complex(4.0F, 0.0F)},
        .af = {make_cgerfsx_complex(4.0F, 0.0F)},
        .ipiv = {1},
        .r = {1.0F},
        .c = {1.0F},
        .b = {make_cgerfsx_complex(8.0F, 0.0F)},
        .x = {make_cgerfsx_complex(2.0F, 0.0F)},
        .rcond = 0.0F,
        .berr = {0.0F},
        .n_err_bnds = 1,
        .err_bnds_norm = {0.0F},
        .err_bnds_comp = {0.0F},
        .nparams = 0,
        .params = {0.0F},
        .work = {make_cgerfsx_complex(0.0F, 0.0F)},
        .rwork = {0.0F},
        .info = -1,
    };
}

static void call_cgerfsx(cgerfsx_case_t *tc) {
    cgerfsx_(&tc->trans, &tc->equed, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, tc->r, tc->c,
             tc->b, &tc->ldb, tc->x, &tc->ldx, &tc->rcond, tc->berr, &tc->n_err_bnds, tc->err_bnds_norm,
             tc->err_bnds_comp, &tc->nparams, tc->params, tc->work, tc->rwork, &tc->info);
}

static void test_cgerfsx_basic(void) {
    TEST_SUITE("cgerfsx_ basic");

    TEST_CASE("Rejects invalid TRANS");
    {
        cgerfsx_case_t tc;

        init_valid_cgerfsx_case(&tc);
        tc.trans = 'Q';
        call_cgerfsx(&tc);

        ASSERT_EQ_INT(tc.info, -1, "cgerfsx_ rejects unsupported TRANS");
    }

    TEST_CASE("Rejects invalid EQUED");
    {
        cgerfsx_case_t tc;

        init_valid_cgerfsx_case(&tc);
        tc.equed = 'Q';
        call_cgerfsx(&tc);

        ASSERT_EQ_INT(tc.info, -2, "cgerfsx_ rejects unsupported EQUED");
    }

    TEST_CASE("Rejects negative N");
    {
        cgerfsx_case_t tc;

        init_valid_cgerfsx_case(&tc);
        tc.n = -1;
        call_cgerfsx(&tc);

        ASSERT_EQ_INT(tc.info, -3, "cgerfsx_ rejects negative N");
    }

    TEST_CASE("Rejects negative NRHS");
    {
        cgerfsx_case_t tc;

        init_valid_cgerfsx_case(&tc);
        tc.nrhs = -1;
        call_cgerfsx(&tc);

        ASSERT_EQ_INT(tc.info, -4, "cgerfsx_ rejects negative NRHS");
    }

    TEST_CASE("Rejects short LDA");
    {
        cgerfsx_case_t tc;

        init_valid_cgerfsx_case(&tc);
        tc.lda = 0;
        call_cgerfsx(&tc);

        ASSERT_EQ_INT(tc.info, -6, "cgerfsx_ rejects short LDA");
    }

    TEST_CASE("Rejects short LDAF");
    {
        cgerfsx_case_t tc;

        init_valid_cgerfsx_case(&tc);
        tc.ldaf = 0;
        call_cgerfsx(&tc);

        ASSERT_EQ_INT(tc.info, -8, "cgerfsx_ rejects short LDAF");
    }

    TEST_CASE("Rejects short LDB");
    {
        cgerfsx_case_t tc;

        init_valid_cgerfsx_case(&tc);
        tc.ldb = 0;
        tc.x[0] = make_cgerfsx_complex(123.0F, -7.0F);
        call_cgerfsx(&tc);

        ASSERT_EQ_INT(tc.info, -13, "cgerfsx_ rejects short LDB");
        ASSERT_EQ_FLT(cgerfsx_real(tc.x[0]), 123.0F, 0.0F, "cgerfsx_ leaves X.real unchanged on LDB error");
        ASSERT_EQ_FLT(cgerfsx_imag(tc.x[0]), -7.0F, 0.0F, "cgerfsx_ leaves X.imag unchanged on LDB error");
    }

    TEST_CASE("Rejects short LDX");
    {
        cgerfsx_case_t tc;

        init_valid_cgerfsx_case(&tc);
        tc.ldx = 0;
        tc.x[0] = make_cgerfsx_complex(-77.0F, 5.0F);
        call_cgerfsx(&tc);

        ASSERT_EQ_INT(tc.info, -15, "cgerfsx_ rejects short LDX");
        ASSERT_EQ_FLT(cgerfsx_real(tc.x[0]), -77.0F, 0.0F, "cgerfsx_ leaves X.real unchanged on LDX error");
        ASSERT_EQ_FLT(cgerfsx_imag(tc.x[0]), 5.0F, 0.0F, "cgerfsx_ leaves X.imag unchanged on LDX error");
    }

    TEST_CASE("Quick return sets success defaults");
    {
        cgerfsx_case_t tc;

        init_valid_cgerfsx_case(&tc);
        tc.n = 0;
        tc.rcond = -1.0F;
        tc.berr[0] = -1.0F;
        tc.err_bnds_norm[0] = -1.0F;
        tc.err_bnds_comp[0] = -1.0F;
        call_cgerfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "cgerfsx_ quick return succeeds");
        ASSERT_EQ_FLT(tc.rcond, 1.0F, 0.0F, "cgerfsx_ quick return reports unit RCOND");
        ASSERT_EQ_FLT(tc.berr[0], 0.0F, 0.0F, "cgerfsx_ quick return zeroes BERR");
        ASSERT_EQ_FLT(tc.err_bnds_norm[0], 1.0F, 0.0F, "cgerfsx_ quick return seeds normwise bound");
        ASSERT_EQ_FLT(tc.err_bnds_comp[0], 1.0F, 0.0F, "cgerfsx_ quick return seeds componentwise bound");
    }

    TEST_CASE("Leaves an exact 1x1 solution unchanged");
    {
        cgerfsx_case_t tc;

        init_valid_cgerfsx_case(&tc);
        call_cgerfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "cgerfsx_ exact 1x1 succeeds");
        ASSERT_EQ_FLT(cgerfsx_real(tc.x[0]), 2.0F, 1.0e-6F, "cgerfsx_ preserves the exact real part");
        ASSERT_EQ_FLT(cgerfsx_imag(tc.x[0]), 0.0F, 1.0e-6F, "cgerfsx_ preserves the exact imaginary part");
        ASSERT_EQ_FLT(tc.berr[0], 0.0F, 1.0e-6F, "cgerfsx_ reports zero backward error for exact solve");
        ASSERT_EQ_FLT(tc.err_bnds_norm[0], 0.0F, 1.0e-6F, "cgerfsx_ reports zero normwise bound for exact solve");
        ASSERT_EQ_FLT(tc.err_bnds_comp[0], 0.0F, 1.0e-6F, "cgerfsx_ reports zero componentwise bound for exact solve");
    }

    TEST_CASE("Refines an inexact 1x1 solution");
    {
        cgerfsx_case_t tc;

        init_valid_cgerfsx_case(&tc);
        tc.x[0] = make_cgerfsx_complex(1.0F, 0.0F);
        call_cgerfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "cgerfsx_ inexact 1x1 succeeds");
        ASSERT_EQ_FLT(cgerfsx_real(tc.x[0]), 2.0F, 1.0e-6F, "cgerfsx_ applies one refinement step to the real part");
        ASSERT_EQ_FLT(cgerfsx_imag(tc.x[0]), 0.0F, 1.0e-6F, "cgerfsx_ keeps the imaginary part stable");
        ASSERT_TRUE(tc.berr[0] > 0.0F, "cgerfsx_ reports positive backward error for inexact input");
        ASSERT_TRUE(tc.err_bnds_norm[0] >= 0.0F, "cgerfsx_ reports nonnegative normwise bound");
        ASSERT_TRUE(tc.err_bnds_comp[0] >= 0.0F, "cgerfsx_ reports nonnegative componentwise bound");
    }
}

int main(void) {
    srand(42);
    test_cgerfsx_basic();
    print_test_summary("cgerfsx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
