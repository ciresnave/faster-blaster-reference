/* Deterministic tests for zgesvx_. */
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
    double ferr[1];
    double berr[1];
    double _Complex work[4];
    double rwork[4];
    int info;
} zgesvx_case_t;

static double _Complex make_complex_double(double real_part, double imag_part) {
    double _Complex value = 0.0;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void init_valid_zgesvx_case(zgesvx_case_t *tc) {
    *tc = (zgesvx_case_t){
        .fact = 'N',
        .trans = 'N',
        .equed = 'N',
        .n = 1,
        .nrhs = 1,
        .lda = 1,
        .ldaf = 1,
        .ldb = 1,
        .ldx = 1,
        .a = {0.0},
        .af = {0.0},
        .ipiv = {0},
        .r = {1.0},
        .c = {1.0},
        .b = {0.0},
        .x = {0.0},
        .rcond = 0.0,
        .ferr = {0.0},
        .berr = {0.0},
        .work = {0.0, 0.0, 0.0, 0.0},
        .rwork = {0.0, 0.0, 0.0, 0.0},
        .info = -1,
    };
    tc->a[0] = make_complex_double(4.0, 0.0);
    tc->af[0] = make_complex_double(0.0, 0.0);
    tc->b[0] = make_complex_double(8.0, 0.0);
    tc->x[0] = make_complex_double(0.0, 0.0);
    tc->work[0] = make_complex_double(0.0, 0.0);
    tc->work[1] = make_complex_double(0.0, 0.0);
    tc->work[2] = make_complex_double(0.0, 0.0);
    tc->work[3] = make_complex_double(0.0, 0.0);
}

static void call_zgesvx(zgesvx_case_t *tc) {
    zgesvx_(&tc->fact, &tc->trans, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, &tc->equed, tc->r,
            tc->c, tc->b, &tc->ldb, tc->x, &tc->ldx, &tc->rcond, tc->ferr, tc->berr, tc->work, tc->rwork, &tc->info);
}

static void test_zgesvx_basic(void) {
    TEST_SUITE("zgesvx_ basic");

    TEST_CASE("Rejects invalid FACT");
    {
        zgesvx_case_t tc;

        init_valid_zgesvx_case(&tc);
        tc.fact = 'Q';
        call_zgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -1, "zgesvx_ rejects unsupported FACT");
    }

    TEST_CASE("Rejects invalid TRANS");
    {
        zgesvx_case_t tc;

        init_valid_zgesvx_case(&tc);
        tc.trans = 'Q';
        call_zgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -2, "zgesvx_ rejects unsupported TRANS");
    }

    TEST_CASE("Rejects negative N");
    {
        zgesvx_case_t tc;

        init_valid_zgesvx_case(&tc);
        tc.n = -1;
        call_zgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -3, "zgesvx_ rejects negative N");
    }

    TEST_CASE("Rejects negative NRHS");
    {
        zgesvx_case_t tc;

        init_valid_zgesvx_case(&tc);
        tc.nrhs = -1;
        call_zgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -4, "zgesvx_ rejects negative NRHS");
    }

    TEST_CASE("Rejects short LDA");
    {
        zgesvx_case_t tc;

        init_valid_zgesvx_case(&tc);
        tc.lda = 0;
        call_zgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -6, "zgesvx_ rejects short LDA");
    }

    TEST_CASE("Rejects short LDAF");
    {
        zgesvx_case_t tc;

        init_valid_zgesvx_case(&tc);
        tc.ldaf = 0;
        call_zgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -8, "zgesvx_ rejects short LDAF");
    }

    TEST_CASE("Rejects invalid EQUED for pre-factored input");
    {
        zgesvx_case_t tc;

        init_valid_zgesvx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'Q';
        call_zgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -10, "zgesvx_ rejects unsupported EQUED");
    }

    TEST_CASE("Rejects nonpositive row scale factors");
    {
        zgesvx_case_t tc;

        init_valid_zgesvx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'R';
        tc.r[0] = 0.0;
        call_zgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -11, "zgesvx_ rejects nonpositive row scaling");
    }

    TEST_CASE("Rejects nonpositive column scale factors");
    {
        zgesvx_case_t tc;

        init_valid_zgesvx_case(&tc);
        tc.fact = 'F';
        tc.equed = 'C';
        tc.c[0] = 0.0;
        call_zgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -12, "zgesvx_ rejects nonpositive column scaling");
    }

    TEST_CASE("Rejects short LDB");
    {
        zgesvx_case_t tc;

        init_valid_zgesvx_case(&tc);
        tc.ldb = 0;
        tc.x[0] = make_complex_double(123.0, -7.0);
        call_zgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -14, "zgesvx_ rejects short LDB");
        ASSERT_EQ_DBL(__real__ tc.x[0], 123.0, 0.0, "zgesvx_ leaves X.real unchanged on LDB error");
        ASSERT_EQ_DBL(__imag__ tc.x[0], -7.0, 0.0, "zgesvx_ leaves X.imag unchanged on LDB error");
    }

    TEST_CASE("Rejects short LDX");
    {
        zgesvx_case_t tc;

        init_valid_zgesvx_case(&tc);
        tc.ldx = 0;
        tc.x[0] = make_complex_double(-77.0, 5.0);
        call_zgesvx(&tc);

        ASSERT_EQ_INT(tc.info, -16, "zgesvx_ rejects short LDX");
        ASSERT_EQ_DBL(__real__ tc.x[0], -77.0, 0.0, "zgesvx_ leaves X.real unchanged on LDX error");
        ASSERT_EQ_DBL(__imag__ tc.x[0], 5.0, 0.0, "zgesvx_ leaves X.imag unchanged on LDX error");
    }

    TEST_CASE("Quick return sets default EQUED and RCOND");
    {
        zgesvx_case_t tc;

        init_valid_zgesvx_case(&tc);
        tc.n = 0;
        tc.nrhs = 0;
        tc.equed = '?';
        tc.rcond = -1.0;
        call_zgesvx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "zgesvx_ quick return succeeds");
        ASSERT_TRUE(tc.equed == 'N', "zgesvx_ quick return resets EQUED");
        ASSERT_EQ_DBL(tc.rcond, 1.0, 0.0, "zgesvx_ quick return reports unit RCOND");
    }

    TEST_CASE("Solves a 1x1 system exactly");
    {
        zgesvx_case_t tc;

        init_valid_zgesvx_case(&tc);
        call_zgesvx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "zgesvx_ returns success");
        ASSERT_TRUE(tc.equed == 'N', "zgesvx_ leaves EQUED as N without equilibration");
        ASSERT_EQ_INT(tc.ipiv[0], 1, "zgesvx_ stores a 1-based pivot index");
        ASSERT_EQ_DBL(__real__ tc.x[0], 2.0, 1.0e-12, "zgesvx_ solves the 1x1 system real part");
        ASSERT_EQ_DBL(__imag__ tc.x[0], 0.0, 1.0e-12, "zgesvx_ solves the 1x1 system imaginary part");
        ASSERT_TRUE(tc.rcond > 0.0, "zgesvx_ reports a positive reciprocal condition estimate");
        ASSERT_TRUE(tc.ferr[0] >= 0.0, "zgesvx_ reports a nonnegative forward error estimate");
        ASSERT_TRUE(tc.berr[0] >= 0.0, "zgesvx_ reports a nonnegative backward error estimate");
    }

    TEST_CASE("Detects a singular 1x1 system");
    {
        zgesvx_case_t tc;

        init_valid_zgesvx_case(&tc);
        tc.a[0] = make_complex_double(0.0, 0.0);
        tc.b[0] = make_complex_double(1.0, 0.0);
        call_zgesvx(&tc);

        ASSERT_EQ_INT(tc.info, 1, "zgesvx_ reports the singular pivot");
    }
}

int main(void) {
    srand(42);
    test_zgesvx_basic();
    print_test_summary("zgesvx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
