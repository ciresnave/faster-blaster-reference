/* Deterministic tests for cgesvxx_. */
#include "../test_common.h"
#include <blas_reference.h>

typedef struct {
    char fact;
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
    float rpvgrw;
    float berr[1];
    int n_err_bnds;
    float err_bnds_norm[1];
    float err_bnds_comp[1];
    int nparams;
    float params[1];
    float _Complex work[4];
    float rwork[4];
    int info;
} cgesvxx_case_t;

static float _Complex make_cgesvxx_complex(float real_part, float imag_part) {
    float _Complex value = 0.0F;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static float cgesvxx_real(float _Complex value) {
    return __real__ value;
}

static float cgesvxx_imag(float _Complex value) {
    return __imag__ value;
}

static void init_valid_cgesvxx_case(cgesvxx_case_t *tc) {
    *tc = (cgesvxx_case_t){
        .fact = 'N',
        .trans = 'N',
        .equed = 'N',
        .n = 1,
        .nrhs = 1,
        .lda = 1,
        .ldaf = 1,
        .ldb = 1,
        .ldx = 1,
        .a = {make_cgesvxx_complex(4.0F, 0.0F)},
        .af = {make_cgesvxx_complex(0.0F, 0.0F)},
        .ipiv = {0},
        .r = {1.0F},
        .c = {1.0F},
        .b = {make_cgesvxx_complex(8.0F, 0.0F)},
        .x = {make_cgesvxx_complex(0.0F, 0.0F)},
        .rcond = 0.0F,
        .rpvgrw = 0.0F,
        .berr = {0.0F},
        .n_err_bnds = 1,
        .err_bnds_norm = {0.0F},
        .err_bnds_comp = {0.0F},
        .nparams = 0,
        .params = {0.0F},
        .work = {make_cgesvxx_complex(0.0F, 0.0F), make_cgesvxx_complex(0.0F, 0.0F), make_cgesvxx_complex(0.0F, 0.0F),
                 make_cgesvxx_complex(0.0F, 0.0F)},
        .rwork = {0.0F, 0.0F, 0.0F, 0.0F},
        .info = -1,
    };
}

static void call_cgesvxx(cgesvxx_case_t *tc) {
    cgesvxx_(&tc->fact, &tc->trans, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, &tc->equed, tc->r,
             tc->c, tc->b, &tc->ldb, tc->x, &tc->ldx, &tc->rcond, &tc->rpvgrw, tc->berr, &tc->n_err_bnds,
             tc->err_bnds_norm, tc->err_bnds_comp, &tc->nparams, tc->params, tc->work, tc->rwork, &tc->info);
}

static void test_cgesvxx_basic(void) {
    TEST_SUITE("cgesvxx_ basic");

    TEST_CASE("Rejects invalid FACT");
    {
        cgesvxx_case_t tc;

        init_valid_cgesvxx_case(&tc);
        tc.fact = 'Q';
        call_cgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -1, "cgesvxx_ rejects unsupported FACT");
    }

    TEST_CASE("Rejects invalid TRANS");
    {
        cgesvxx_case_t tc;

        init_valid_cgesvxx_case(&tc);
        tc.trans = 'Q';
        call_cgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -2, "cgesvxx_ rejects unsupported TRANS");
    }

    TEST_CASE("Rejects negative N");
    {
        cgesvxx_case_t tc;

        init_valid_cgesvxx_case(&tc);
        tc.n = -1;
        call_cgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -3, "cgesvxx_ rejects negative N");
    }

    TEST_CASE("Rejects negative NRHS");
    {
        cgesvxx_case_t tc;

        init_valid_cgesvxx_case(&tc);
        tc.nrhs = -1;
        call_cgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -4, "cgesvxx_ rejects negative NRHS");
    }

    TEST_CASE("Rejects short LDA");
    {
        cgesvxx_case_t tc;

        init_valid_cgesvxx_case(&tc);
        tc.lda = 0;
        call_cgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -6, "cgesvxx_ rejects short LDA");
    }

    TEST_CASE("Rejects short LDAF");
    {
        cgesvxx_case_t tc;

        init_valid_cgesvxx_case(&tc);
        tc.ldaf = 0;
        call_cgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -8, "cgesvxx_ rejects short LDAF");
    }

    TEST_CASE("Rejects invalid EQUED for pre-factored input");
    {
        cgesvxx_case_t tc;

        init_valid_cgesvxx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'Q';
        call_cgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -10, "cgesvxx_ rejects unsupported EQUED");
    }

    TEST_CASE("Rejects nonpositive row scale factors");
    {
        cgesvxx_case_t tc;

        init_valid_cgesvxx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'R';
        tc.r[0] = 0.0F;
        call_cgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -11, "cgesvxx_ rejects nonpositive row scaling");
    }

    TEST_CASE("Rejects nonpositive column scale factors");
    {
        cgesvxx_case_t tc;

        init_valid_cgesvxx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'C';
        tc.c[0] = 0.0F;
        call_cgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -12, "cgesvxx_ rejects nonpositive column scaling");
    }

    TEST_CASE("Rejects short LDB");
    {
        cgesvxx_case_t tc;

        init_valid_cgesvxx_case(&tc);
        tc.ldb = 0;
        tc.x[0] = make_cgesvxx_complex(123.0F, -7.0F);
        call_cgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -14, "cgesvxx_ rejects short LDB");
        ASSERT_EQ_FLT(cgesvxx_real(tc.x[0]), 123.0F, 0.0F, "cgesvxx_ leaves X.real unchanged on LDB error");
        ASSERT_EQ_FLT(cgesvxx_imag(tc.x[0]), -7.0F, 0.0F, "cgesvxx_ leaves X.imag unchanged on LDB error");
    }

    TEST_CASE("Rejects short LDX");
    {
        cgesvxx_case_t tc;

        init_valid_cgesvxx_case(&tc);
        tc.ldx = 0;
        tc.x[0] = make_cgesvxx_complex(-77.0F, 5.0F);
        call_cgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -16, "cgesvxx_ rejects short LDX");
        ASSERT_EQ_FLT(cgesvxx_real(tc.x[0]), -77.0F, 0.0F, "cgesvxx_ leaves X.real unchanged on LDX error");
        ASSERT_EQ_FLT(cgesvxx_imag(tc.x[0]), 5.0F, 0.0F, "cgesvxx_ leaves X.imag unchanged on LDX error");
    }

    TEST_CASE("Quick return preserves success defaults");
    {
        cgesvxx_case_t tc;

        init_valid_cgesvxx_case(&tc);
        tc.n = 0;
        tc.nrhs = 0;
        tc.equed = '?';
        tc.rcond = -1.0F;
        call_cgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "cgesvxx_ quick return succeeds");
        ASSERT_TRUE(tc.equed == 'N', "cgesvxx_ quick return resets EQUED");
        ASSERT_EQ_FLT(tc.rcond, 1.0F, 0.0F, "cgesvxx_ quick return reports unit RCOND");
    }

    TEST_CASE("Solves a 1x1 system exactly");
    {
        cgesvxx_case_t tc;

        init_valid_cgesvxx_case(&tc);
        call_cgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "cgesvxx_ returns success");
        ASSERT_TRUE(tc.equed == 'N', "cgesvxx_ leaves EQUED as N without equilibration");
        ASSERT_EQ_INT(tc.ipiv[0], 1, "cgesvxx_ stores a 1-based pivot index");
        ASSERT_EQ_FLT(cgesvxx_real(tc.x[0]), 2.0F, 1.0e-5F, "cgesvxx_ solves the 1x1 system real part");
        ASSERT_EQ_FLT(cgesvxx_imag(tc.x[0]), 0.0F, 1.0e-6F, "cgesvxx_ solves the 1x1 system imaginary part");
        ASSERT_TRUE(tc.rcond > 0.0F, "cgesvxx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(tc.rpvgrw > 0.0F, "cgesvxx_ reports a positive reciprocal pivot-growth estimate");
        ASSERT_TRUE(tc.berr[0] >= 0.0F, "cgesvxx_ reports a nonnegative backward error estimate");
        ASSERT_TRUE(tc.err_bnds_norm[0] >= 0.0F, "cgesvxx_ reports a nonnegative normwise error bound");
        ASSERT_TRUE(tc.err_bnds_comp[0] >= 0.0F, "cgesvxx_ reports a nonnegative componentwise error bound");
    }

    TEST_CASE("Detects a singular 1x1 system");
    {
        cgesvxx_case_t tc;

        init_valid_cgesvxx_case(&tc);
        tc.a[0] = make_cgesvxx_complex(0.0F, 0.0F);
        tc.b[0] = make_cgesvxx_complex(1.0F, 0.0F);
        call_cgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, 1, "cgesvxx_ reports the singular pivot");
    }
}

int main(void) {
    srand(42);
    test_cgesvxx_basic();
    print_test_summary("cgesvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
