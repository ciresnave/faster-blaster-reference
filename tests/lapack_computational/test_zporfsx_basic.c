/* Deterministic tests for zporfsx_. */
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
} zporfsx_case_t;

static double _Complex make_zporfsx_complex(double real_part, double imag_part) {
    double _Complex value = 0.0;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static double zporfsx_real(double _Complex value) {
    return __real__ value;
}

static double zporfsx_imag(double _Complex value) {
    return __imag__ value;
}

static void init_valid_zporfsx_case(zporfsx_case_t *tc) {
    *tc = (zporfsx_case_t){
        .uplo = 'L',
        .equed = 'N',
        .n = 1,
        .nrhs = 1,
        .lda = 1,
        .ldaf = 1,
        .ldb = 1,
        .ldx = 1,
        .a = {make_zporfsx_complex(4.0, 0.0)},
        .af = {make_zporfsx_complex(2.0, 0.0)},
        .s = {1.0},
        .b = {make_zporfsx_complex(8.0, 0.0)},
        .x = {make_zporfsx_complex(2.0, 0.0)},
        .rcond = 0.0,
        .berr = {0.0},
        .n_err_bnds = 1,
        .err_bnds_norm = {0.0},
        .err_bnds_comp = {0.0},
        .n_params = 0,
        .params = {0.0},
        .work = {make_zporfsx_complex(0.0, 0.0), make_zporfsx_complex(0.0, 0.0),
                 make_zporfsx_complex(0.0, 0.0), make_zporfsx_complex(0.0, 0.0)},
        .rwork = {0.0, 0.0, 0.0, 0.0},
        .info = -1,
    };
}

static void call_zporfsx(zporfsx_case_t *tc) {
    zporfsx_(&tc->uplo, &tc->equed, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->s, tc->b, &tc->ldb,
             tc->x, &tc->ldx, &tc->rcond, tc->berr, &tc->n_err_bnds, tc->err_bnds_norm, tc->err_bnds_comp,
             &tc->n_params, tc->params, tc->work, tc->rwork, &tc->info);
}

static void test_zporfsx_basic(void) {
    TEST_SUITE("zporfsx_ basic");

    TEST_CASE("Rejects invalid UPLO");
    {
        zporfsx_case_t tc;

        init_valid_zporfsx_case(&tc);
        tc.uplo = 'Q';
        call_zporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -1, "zporfsx_ rejects unsupported UPLO");
    }

    TEST_CASE("Rejects invalid EQUED");
    {
        zporfsx_case_t tc;

        init_valid_zporfsx_case(&tc);
        tc.equed = 'Q';
        call_zporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -2, "zporfsx_ rejects unsupported EQUED");
    }

    TEST_CASE("Rejects negative N");
    {
        zporfsx_case_t tc;

        init_valid_zporfsx_case(&tc);
        tc.n = -1;
        call_zporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -3, "zporfsx_ rejects negative N");
    }

    TEST_CASE("Rejects negative NRHS");
    {
        zporfsx_case_t tc;

        init_valid_zporfsx_case(&tc);
        tc.nrhs = -1;
        call_zporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -4, "zporfsx_ rejects negative NRHS");
    }

    TEST_CASE("Rejects short LDA");
    {
        zporfsx_case_t tc;

        init_valid_zporfsx_case(&tc);
        tc.lda = 0;
        call_zporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -6, "zporfsx_ rejects short LDA");
    }

    TEST_CASE("Rejects short LDAF");
    {
        zporfsx_case_t tc;

        init_valid_zporfsx_case(&tc);
        tc.ldaf = 0;
        call_zporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -8, "zporfsx_ rejects short LDAF");
    }

    TEST_CASE("Rejects short LDB");
    {
        zporfsx_case_t tc;

        init_valid_zporfsx_case(&tc);
        tc.ldb = 0;
        tc.x[0] = make_zporfsx_complex(123.0, -7.0);
        call_zporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -11, "zporfsx_ rejects short LDB");
        ASSERT_EQ_DBL(zporfsx_real(tc.x[0]), 123.0, 0.0, "zporfsx_ leaves X.real unchanged on LDB error");
        ASSERT_EQ_DBL(zporfsx_imag(tc.x[0]), -7.0, 0.0, "zporfsx_ leaves X.imag unchanged on LDB error");
    }

    TEST_CASE("Rejects short LDX");
    {
        zporfsx_case_t tc;

        init_valid_zporfsx_case(&tc);
        tc.ldx = 0;
        tc.x[0] = make_zporfsx_complex(-77.0, 5.0);
        call_zporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -13, "zporfsx_ rejects short LDX");
        ASSERT_EQ_DBL(zporfsx_real(tc.x[0]), -77.0, 0.0, "zporfsx_ leaves X.real unchanged on LDX error");
        ASSERT_EQ_DBL(zporfsx_imag(tc.x[0]), 5.0, 0.0, "zporfsx_ leaves X.imag unchanged on LDX error");
    }

    TEST_CASE("Quick return sets success defaults");
    {
        zporfsx_case_t tc;

        init_valid_zporfsx_case(&tc);
        tc.n = 0;
        tc.rcond = -1.0;
        tc.berr[0] = -1.0;
        tc.err_bnds_norm[0] = -1.0;
        tc.err_bnds_comp[0] = -1.0;
        call_zporfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "zporfsx_ quick return succeeds");
        ASSERT_EQ_DBL(tc.rcond, 1.0, 0.0, "zporfsx_ quick return reports unit RCOND");
        ASSERT_EQ_DBL(tc.berr[0], 0.0, 0.0, "zporfsx_ quick return zeroes BERR");
        ASSERT_EQ_DBL(tc.err_bnds_norm[0], 1.0, 0.0, "zporfsx_ quick return seeds normwise bound");
        ASSERT_EQ_DBL(tc.err_bnds_comp[0], 1.0, 0.0, "zporfsx_ quick return seeds componentwise bound");
    }

    TEST_CASE("Leaves an exact 1x1 solution unchanged");
    {
        zporfsx_case_t tc;

        init_valid_zporfsx_case(&tc);
        call_zporfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "zporfsx_ exact 1x1 succeeds");
        ASSERT_EQ_DBL(zporfsx_real(tc.x[0]), 2.0, 1.0e-12, "zporfsx_ preserves the exact real part");
        ASSERT_EQ_DBL(zporfsx_imag(tc.x[0]), 0.0, 1.0e-12, "zporfsx_ preserves the exact imaginary part");
        ASSERT_EQ_DBL(tc.berr[0], 0.0, 1.0e-12, "zporfsx_ reports zero backward error for exact solve");
        ASSERT_EQ_DBL(tc.err_bnds_norm[0], 0.0, 1.0e-12, "zporfsx_ reports zero normwise bound for exact solve");
        ASSERT_EQ_DBL(tc.err_bnds_comp[0], 0.0, 1.0e-12, "zporfsx_ reports zero componentwise bound for exact solve");
    }

    TEST_CASE("Refines an inexact 1x1 solution");
    {
        zporfsx_case_t tc;

        init_valid_zporfsx_case(&tc);
        tc.x[0] = make_zporfsx_complex(1.0, 0.0);
        call_zporfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "zporfsx_ inexact 1x1 succeeds");
        ASSERT_EQ_DBL(zporfsx_real(tc.x[0]), 2.0, 1.0e-12, "zporfsx_ applies one refinement step to the real part");
        ASSERT_EQ_DBL(zporfsx_imag(tc.x[0]), 0.0, 1.0e-12, "zporfsx_ keeps the imaginary part stable");
        ASSERT_TRUE(tc.berr[0] > 0.0, "zporfsx_ reports positive backward error for inexact input");
        ASSERT_TRUE(tc.err_bnds_norm[0] >= 0.0, "zporfsx_ reports nonnegative normwise bound");
        ASSERT_TRUE(tc.err_bnds_comp[0] >= 0.0, "zporfsx_ reports nonnegative componentwise bound");
    }
}

int main(void) {
    srand(42);
    test_zporfsx_basic();
    print_test_summary("zporfsx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
