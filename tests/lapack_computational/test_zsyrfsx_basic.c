/* Deterministic tests for zsyrfsx_. */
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
    double _Complex a[1];
    double _Complex af[1];
    int ipiv[1];
    double s[1];
    double _Complex b[1];
    double _Complex x[1];
    double rcond;
    double berr[1];
    int n_err_bnds;
    double err_bnds_norm[1];
    double err_bnds_comp[1];
    int n_params;
    double params[1];
    double _Complex work[4];
    double rwork[4];
    int info;
} zsyrfsx_case_t;

static double _Complex make_zsyrfsx_complex(double real_part, double imag_part) {
    double _Complex value = 0.0;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static double zsyrfsx_real(double _Complex value) {
    return __real__ value;
}

static double zsyrfsx_imag(double _Complex value) {
    return __imag__ value;
}

static void init_valid_zsyrfsx_case(zsyrfsx_case_t *tc) {
    *tc = (zsyrfsx_case_t){
        .uplo = 'U',
        .equed = 'N',
        .n = 1,
        .nrhs = 1,
        .lda = 1,
        .ldaf = 1,
        .ldb = 1,
        .ldx = 1,
        .a = {make_zsyrfsx_complex(4.0, 0.0)},
        .af = {make_zsyrfsx_complex(4.0, 0.0)},
        .ipiv = {1},
        .s = {1.0},
        .b = {make_zsyrfsx_complex(8.0, 0.0)},
        .x = {make_zsyrfsx_complex(2.0, 0.0)},
        .rcond = 0.0,
        .berr = {0.0},
        .n_err_bnds = 1,
        .err_bnds_norm = {0.0},
        .err_bnds_comp = {0.0},
        .n_params = 0,
        .params = {0.0},
        .work = {make_zsyrfsx_complex(0.0, 0.0), make_zsyrfsx_complex(0.0, 0.0),
                 make_zsyrfsx_complex(0.0, 0.0), make_zsyrfsx_complex(0.0, 0.0)},
        .rwork = {0.0, 0.0, 0.0, 0.0},
        .info = -1,
    };
}

static void call_zsyrfsx(zsyrfsx_case_t *tc) {
    zsyrfsx_(&tc->uplo, &tc->equed, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, tc->s, tc->b,
             &tc->ldb, tc->x, &tc->ldx, &tc->rcond, tc->berr, &tc->n_err_bnds, tc->err_bnds_norm,
             tc->err_bnds_comp, &tc->n_params, tc->params, tc->work, tc->rwork, &tc->info);
}

static void test_zsyrfsx_basic(void) {
    TEST_SUITE("zsyrfsx_ basic");

    TEST_CASE("Rejects invalid UPLO");
    {
        zsyrfsx_case_t tc;

        init_valid_zsyrfsx_case(&tc);
        tc.uplo = 'Q';
        call_zsyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -1, "zsyrfsx_ rejects unsupported UPLO");
    }

    TEST_CASE("Rejects invalid EQUED");
    {
        zsyrfsx_case_t tc;

        init_valid_zsyrfsx_case(&tc);
        tc.equed = 'Q';
        call_zsyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -2, "zsyrfsx_ rejects unsupported EQUED");
    }

    TEST_CASE("Rejects negative N");
    {
        zsyrfsx_case_t tc;

        init_valid_zsyrfsx_case(&tc);
        tc.n = -1;
        call_zsyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -3, "zsyrfsx_ rejects negative N");
    }

    TEST_CASE("Rejects negative NRHS");
    {
        zsyrfsx_case_t tc;

        init_valid_zsyrfsx_case(&tc);
        tc.nrhs = -1;
        call_zsyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -4, "zsyrfsx_ rejects negative NRHS");
    }

    TEST_CASE("Rejects short LDA");
    {
        zsyrfsx_case_t tc;

        init_valid_zsyrfsx_case(&tc);
        tc.lda = 0;
        call_zsyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -6, "zsyrfsx_ rejects short LDA");
    }

    TEST_CASE("Rejects short LDAF");
    {
        zsyrfsx_case_t tc;

        init_valid_zsyrfsx_case(&tc);
        tc.ldaf = 0;
        call_zsyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -8, "zsyrfsx_ rejects short LDAF");
    }

    TEST_CASE("Rejects short LDB");
    {
        zsyrfsx_case_t tc;

        init_valid_zsyrfsx_case(&tc);
        tc.ldb = 0;
        tc.x[0] = make_zsyrfsx_complex(123.0, -7.0);
        call_zsyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -12, "zsyrfsx_ rejects short LDB");
        ASSERT_EQ_DBL(zsyrfsx_real(tc.x[0]), 123.0, 0.0, "zsyrfsx_ leaves X.real unchanged on LDB error");
        ASSERT_EQ_DBL(zsyrfsx_imag(tc.x[0]), -7.0, 0.0, "zsyrfsx_ leaves X.imag unchanged on LDB error");
    }

    TEST_CASE("Rejects short LDX");
    {
        zsyrfsx_case_t tc;

        init_valid_zsyrfsx_case(&tc);
        tc.ldx = 0;
        tc.x[0] = make_zsyrfsx_complex(-77.0, 5.0);
        call_zsyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -14, "zsyrfsx_ rejects short LDX");
        ASSERT_EQ_DBL(zsyrfsx_real(tc.x[0]), -77.0, 0.0, "zsyrfsx_ leaves X.real unchanged on LDX error");
        ASSERT_EQ_DBL(zsyrfsx_imag(tc.x[0]), 5.0, 0.0, "zsyrfsx_ leaves X.imag unchanged on LDX error");
    }

    TEST_CASE("Quick return sets success defaults");
    {
        zsyrfsx_case_t tc;

        init_valid_zsyrfsx_case(&tc);
        tc.n = 0;
        tc.rcond = -1.0;
        tc.berr[0] = -1.0;
        tc.err_bnds_norm[0] = -1.0;
        tc.err_bnds_comp[0] = -1.0;
        call_zsyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "zsyrfsx_ quick return succeeds");
        ASSERT_EQ_DBL(tc.rcond, 1.0, 0.0, "zsyrfsx_ quick return reports unit RCOND");
        ASSERT_EQ_DBL(tc.berr[0], 0.0, 0.0, "zsyrfsx_ quick return zeroes BERR");
        ASSERT_EQ_DBL(tc.err_bnds_norm[0], 1.0, 0.0, "zsyrfsx_ quick return seeds normwise bound");
        ASSERT_EQ_DBL(tc.err_bnds_comp[0], 1.0, 0.0, "zsyrfsx_ quick return seeds componentwise bound");
    }

    TEST_CASE("Leaves an exact 1x1 solution unchanged");
    {
        zsyrfsx_case_t tc;

        init_valid_zsyrfsx_case(&tc);
        call_zsyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "zsyrfsx_ exact 1x1 succeeds");
        ASSERT_EQ_DBL(zsyrfsx_real(tc.x[0]), 2.0, 1.0e-12, "zsyrfsx_ preserves the exact real part");
        ASSERT_EQ_DBL(zsyrfsx_imag(tc.x[0]), 0.0, 1.0e-12, "zsyrfsx_ preserves the exact imaginary part");
        ASSERT_EQ_DBL(tc.berr[0], 0.0, 1.0e-12, "zsyrfsx_ reports zero backward error for exact solve");
        ASSERT_EQ_DBL(tc.err_bnds_norm[0], 0.0, 1.0e-12, "zsyrfsx_ reports zero normwise bound for exact solve");
        ASSERT_EQ_DBL(tc.err_bnds_comp[0], 0.0, 1.0e-12, "zsyrfsx_ reports zero componentwise bound for exact solve");
    }

    TEST_CASE("Refines an inexact 1x1 solution");
    {
        zsyrfsx_case_t tc;

        init_valid_zsyrfsx_case(&tc);
        tc.x[0] = make_zsyrfsx_complex(1.0, 0.0);
        call_zsyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "zsyrfsx_ inexact 1x1 succeeds");
        ASSERT_EQ_DBL(zsyrfsx_real(tc.x[0]), 2.0, 1.0e-12, "zsyrfsx_ applies one refinement step to the real part");
        ASSERT_EQ_DBL(zsyrfsx_imag(tc.x[0]), 0.0, 1.0e-12, "zsyrfsx_ keeps the imaginary part stable");
        ASSERT_TRUE(tc.berr[0] > 0.0, "zsyrfsx_ reports positive backward error for inexact input");
        ASSERT_TRUE(tc.err_bnds_norm[0] >= 0.0, "zsyrfsx_ reports nonnegative normwise bound");
        ASSERT_TRUE(tc.err_bnds_comp[0] >= 0.0, "zsyrfsx_ reports nonnegative componentwise bound");
    }
}

int main(void) {
    srand(42);
    test_zsyrfsx_basic();
    print_test_summary("zsyrfsx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
