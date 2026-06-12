/* Deterministic tests for zgesvxx_. */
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
    double _Complex a[1];
    double _Complex af[1];
    int ipiv[1];
    double r[1];
    double c[1];
    double _Complex b[1];
    double _Complex x[1];
    double rcond;
    double rpvgrw;
    double berr[1];
    int n_err_bnds;
    double err_bnds_norm[1];
    double err_bnds_comp[1];
    int nparams;
    double params[1];
    double _Complex work[4];
    double rwork[4];
    int info;
} zgesvxx_case_t;

static double _Complex make_zgesvxx_complex(double real_part, double imag_part) {
    double _Complex value = 0.0;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static double zgesvxx_real(double _Complex value) {
    return __real__ value;
}

static double zgesvxx_imag(double _Complex value) {
    return __imag__ value;
}

static void init_valid_zgesvxx_case(zgesvxx_case_t *tc) {
    *tc = (zgesvxx_case_t){
        .fact = 'N',
        .trans = 'N',
        .equed = 'N',
        .n = 1,
        .nrhs = 1,
        .lda = 1,
        .ldaf = 1,
        .ldb = 1,
        .ldx = 1,
        .a = {make_zgesvxx_complex(4.0, 0.0)},
        .af = {make_zgesvxx_complex(0.0, 0.0)},
        .ipiv = {0},
        .r = {1.0},
        .c = {1.0},
        .b = {make_zgesvxx_complex(8.0, 0.0)},
        .x = {make_zgesvxx_complex(0.0, 0.0)},
        .rcond = 0.0,
        .rpvgrw = 0.0,
        .berr = {0.0},
        .n_err_bnds = 1,
        .err_bnds_norm = {0.0},
        .err_bnds_comp = {0.0},
        .nparams = 0,
        .params = {0.0},
        .work = {make_zgesvxx_complex(0.0, 0.0), make_zgesvxx_complex(0.0, 0.0), make_zgesvxx_complex(0.0, 0.0),
                 make_zgesvxx_complex(0.0, 0.0)},
        .rwork = {0.0, 0.0, 0.0, 0.0},
        .info = -1,
    };
}

static void call_zgesvxx(zgesvxx_case_t *tc) {
    zgesvxx_(&tc->fact, &tc->trans, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, &tc->equed, tc->r,
             tc->c, tc->b, &tc->ldb, tc->x, &tc->ldx, &tc->rcond, &tc->rpvgrw, tc->berr, &tc->n_err_bnds,
             tc->err_bnds_norm, tc->err_bnds_comp, &tc->nparams, tc->params, tc->work, tc->rwork, &tc->info);
}

static void test_zgesvxx_basic(void) {
    TEST_SUITE("zgesvxx_ basic");

    TEST_CASE("Rejects invalid FACT");
    {
        zgesvxx_case_t tc;

        init_valid_zgesvxx_case(&tc);
        tc.fact = 'Q';
        call_zgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -1, "zgesvxx_ rejects unsupported FACT");
    }

    TEST_CASE("Rejects invalid TRANS");
    {
        zgesvxx_case_t tc;

        init_valid_zgesvxx_case(&tc);
        tc.trans = 'Q';
        call_zgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -2, "zgesvxx_ rejects unsupported TRANS");
    }

    TEST_CASE("Rejects negative N");
    {
        zgesvxx_case_t tc;

        init_valid_zgesvxx_case(&tc);
        tc.n = -1;
        call_zgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -3, "zgesvxx_ rejects negative N");
    }

    TEST_CASE("Rejects negative NRHS");
    {
        zgesvxx_case_t tc;

        init_valid_zgesvxx_case(&tc);
        tc.nrhs = -1;
        call_zgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -4, "zgesvxx_ rejects negative NRHS");
    }

    TEST_CASE("Rejects short LDA");
    {
        zgesvxx_case_t tc;

        init_valid_zgesvxx_case(&tc);
        tc.lda = 0;
        call_zgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -6, "zgesvxx_ rejects short LDA");
    }

    TEST_CASE("Rejects short LDAF");
    {
        zgesvxx_case_t tc;

        init_valid_zgesvxx_case(&tc);
        tc.ldaf = 0;
        call_zgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -8, "zgesvxx_ rejects short LDAF");
    }

    TEST_CASE("Rejects invalid EQUED for pre-factored input");
    {
        zgesvxx_case_t tc;

        init_valid_zgesvxx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'Q';
        call_zgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -10, "zgesvxx_ rejects unsupported EQUED");
    }

    TEST_CASE("Rejects nonpositive row scale factors");
    {
        zgesvxx_case_t tc;

        init_valid_zgesvxx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'R';
        tc.r[0] = 0.0;
        call_zgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -11, "zgesvxx_ rejects nonpositive row scaling");
    }

    TEST_CASE("Rejects nonpositive column scale factors");
    {
        zgesvxx_case_t tc;

        init_valid_zgesvxx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'C';
        tc.c[0] = 0.0;
        call_zgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -12, "zgesvxx_ rejects nonpositive column scaling");
    }

    TEST_CASE("Rejects short LDB");
    {
        zgesvxx_case_t tc;

        init_valid_zgesvxx_case(&tc);
        tc.ldb = 0;
        tc.x[0] = make_zgesvxx_complex(123.0, -7.0);
        call_zgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -14, "zgesvxx_ rejects short LDB");
        ASSERT_EQ_DBL(zgesvxx_real(tc.x[0]), 123.0, 0.0, "zgesvxx_ leaves X.real unchanged on LDB error");
        ASSERT_EQ_DBL(zgesvxx_imag(tc.x[0]), -7.0, 0.0, "zgesvxx_ leaves X.imag unchanged on LDB error");
    }

    TEST_CASE("Rejects short LDX");
    {
        zgesvxx_case_t tc;

        init_valid_zgesvxx_case(&tc);
        tc.ldx = 0;
        tc.x[0] = make_zgesvxx_complex(-77.0, 5.0);
        call_zgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, -16, "zgesvxx_ rejects short LDX");
        ASSERT_EQ_DBL(zgesvxx_real(tc.x[0]), -77.0, 0.0, "zgesvxx_ leaves X.real unchanged on LDX error");
        ASSERT_EQ_DBL(zgesvxx_imag(tc.x[0]), 5.0, 0.0, "zgesvxx_ leaves X.imag unchanged on LDX error");
    }

    TEST_CASE("Quick return preserves success defaults");
    {
        zgesvxx_case_t tc;

        init_valid_zgesvxx_case(&tc);
        tc.n = 0;
        tc.nrhs = 0;
        tc.equed = '?';
        tc.rcond = -1.0;
        call_zgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "zgesvxx_ quick return succeeds");
        ASSERT_TRUE(tc.equed == 'N', "zgesvxx_ quick return resets EQUED");
        ASSERT_EQ_DBL(tc.rcond, 1.0, 0.0, "zgesvxx_ quick return reports unit RCOND");
    }

    TEST_CASE("Solves a 1x1 system exactly");
    {
        zgesvxx_case_t tc;

        init_valid_zgesvxx_case(&tc);
        call_zgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "zgesvxx_ returns success");
        ASSERT_TRUE(tc.equed == 'N', "zgesvxx_ leaves EQUED as N without equilibration");
        ASSERT_EQ_INT(tc.ipiv[0], 1, "zgesvxx_ stores a 1-based pivot index");
        ASSERT_EQ_DBL(zgesvxx_real(tc.x[0]), 2.0, 1.0e-12, "zgesvxx_ solves the 1x1 system real part");
        ASSERT_EQ_DBL(zgesvxx_imag(tc.x[0]), 0.0, 1.0e-12, "zgesvxx_ solves the 1x1 system imaginary part");
        ASSERT_TRUE(tc.rcond > 0.0, "zgesvxx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(tc.rpvgrw > 0.0, "zgesvxx_ reports a positive reciprocal pivot-growth estimate");
        ASSERT_TRUE(tc.berr[0] >= 0.0, "zgesvxx_ reports a nonnegative backward error estimate");
        ASSERT_TRUE(tc.err_bnds_norm[0] >= 0.0, "zgesvxx_ reports a nonnegative normwise error bound");
        ASSERT_TRUE(tc.err_bnds_comp[0] >= 0.0, "zgesvxx_ reports a nonnegative componentwise error bound");
    }

    TEST_CASE("Detects a singular 1x1 system");
    {
        zgesvxx_case_t tc;

        init_valid_zgesvxx_case(&tc);
        tc.a[0] = make_zgesvxx_complex(0.0, 0.0);
        tc.b[0] = make_zgesvxx_complex(1.0, 0.0);
        call_zgesvxx(&tc);

        ASSERT_EQ_INT(tc.info, 1, "zgesvxx_ reports the singular pivot");
    }
}

int main(void) {
    srand(42);
    test_zgesvxx_basic();
    print_test_summary("zgesvxx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
