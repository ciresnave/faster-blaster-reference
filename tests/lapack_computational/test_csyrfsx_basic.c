/* Deterministic tests for csyrfsx_. */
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
    float _Complex a[1];
    float _Complex af[1];
    int ipiv[1];
    float s[1];
    float _Complex b[1];
    float _Complex x[1];
    float rcond;
    float berr[1];
    int n_err_bnds;
    float err_bnds_norm[1];
    float err_bnds_comp[1];
    int n_params;
    float params[1];
    float _Complex work[4];
    float rwork[4];
    int info;
} csyrfsx_case_t;

static float _Complex make_csyrfsx_complex(float real_part, float imag_part) {
    float _Complex value = 0.0F;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static float csyrfsx_real(float _Complex value) {
    return __real__ value;
}

static float csyrfsx_imag(float _Complex value) {
    return __imag__ value;
}

static void init_valid_csyrfsx_case(csyrfsx_case_t *tc) {
    *tc = (csyrfsx_case_t){
        .uplo = 'U',
        .equed = 'N',
        .n = 1,
        .nrhs = 1,
        .lda = 1,
        .ldaf = 1,
        .ldb = 1,
        .ldx = 1,
        .a = {make_csyrfsx_complex(4.0F, 0.0F)},
        .af = {make_csyrfsx_complex(4.0F, 0.0F)},
        .ipiv = {1},
        .s = {1.0F},
        .b = {make_csyrfsx_complex(8.0F, 0.0F)},
        .x = {make_csyrfsx_complex(2.0F, 0.0F)},
        .rcond = 0.0F,
        .berr = {0.0F},
        .n_err_bnds = 1,
        .err_bnds_norm = {0.0F},
        .err_bnds_comp = {0.0F},
        .n_params = 0,
        .params = {0.0F},
        .work = {make_csyrfsx_complex(0.0F, 0.0F), make_csyrfsx_complex(0.0F, 0.0F),
                 make_csyrfsx_complex(0.0F, 0.0F), make_csyrfsx_complex(0.0F, 0.0F)},
        .rwork = {0.0F, 0.0F, 0.0F, 0.0F},
        .info = -1,
    };
}

static void call_csyrfsx(csyrfsx_case_t *tc) {
    csyrfsx_(&tc->uplo, &tc->equed, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->ipiv, tc->s, tc->b,
             &tc->ldb, tc->x, &tc->ldx, &tc->rcond, tc->berr, &tc->n_err_bnds, tc->err_bnds_norm,
             tc->err_bnds_comp, &tc->n_params, tc->params, tc->work, tc->rwork, &tc->info);
}

static void test_csyrfsx_basic(void) {
    TEST_SUITE("csyrfsx_ basic");

    TEST_CASE("Rejects invalid UPLO");
    {
        csyrfsx_case_t tc;

        init_valid_csyrfsx_case(&tc);
        tc.uplo = 'Q';
        call_csyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -1, "csyrfsx_ rejects unsupported UPLO");
    }

    TEST_CASE("Rejects invalid EQUED");
    {
        csyrfsx_case_t tc;

        init_valid_csyrfsx_case(&tc);
        tc.equed = 'Q';
        call_csyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -2, "csyrfsx_ rejects unsupported EQUED");
    }

    TEST_CASE("Rejects negative N");
    {
        csyrfsx_case_t tc;

        init_valid_csyrfsx_case(&tc);
        tc.n = -1;
        call_csyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -3, "csyrfsx_ rejects negative N");
    }

    TEST_CASE("Rejects negative NRHS");
    {
        csyrfsx_case_t tc;

        init_valid_csyrfsx_case(&tc);
        tc.nrhs = -1;
        call_csyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -4, "csyrfsx_ rejects negative NRHS");
    }

    TEST_CASE("Rejects short LDA");
    {
        csyrfsx_case_t tc;

        init_valid_csyrfsx_case(&tc);
        tc.lda = 0;
        call_csyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -6, "csyrfsx_ rejects short LDA");
    }

    TEST_CASE("Rejects short LDAF");
    {
        csyrfsx_case_t tc;

        init_valid_csyrfsx_case(&tc);
        tc.ldaf = 0;
        call_csyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -8, "csyrfsx_ rejects short LDAF");
    }

    TEST_CASE("Rejects short LDB");
    {
        csyrfsx_case_t tc;

        init_valid_csyrfsx_case(&tc);
        tc.ldb = 0;
        tc.x[0] = make_csyrfsx_complex(123.0F, -7.0F);
        call_csyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -12, "csyrfsx_ rejects short LDB");
        ASSERT_EQ_FLT(csyrfsx_real(tc.x[0]), 123.0F, 0.0F, "csyrfsx_ leaves X.real unchanged on LDB error");
        ASSERT_EQ_FLT(csyrfsx_imag(tc.x[0]), -7.0F, 0.0F, "csyrfsx_ leaves X.imag unchanged on LDB error");
    }

    TEST_CASE("Rejects short LDX");
    {
        csyrfsx_case_t tc;

        init_valid_csyrfsx_case(&tc);
        tc.ldx = 0;
        tc.x[0] = make_csyrfsx_complex(-77.0F, 5.0F);
        call_csyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, -14, "csyrfsx_ rejects short LDX");
        ASSERT_EQ_FLT(csyrfsx_real(tc.x[0]), -77.0F, 0.0F, "csyrfsx_ leaves X.real unchanged on LDX error");
        ASSERT_EQ_FLT(csyrfsx_imag(tc.x[0]), 5.0F, 0.0F, "csyrfsx_ leaves X.imag unchanged on LDX error");
    }

    TEST_CASE("Quick return sets success defaults");
    {
        csyrfsx_case_t tc;

        init_valid_csyrfsx_case(&tc);
        tc.n = 0;
        tc.rcond = -1.0F;
        tc.berr[0] = -1.0F;
        tc.err_bnds_norm[0] = -1.0F;
        tc.err_bnds_comp[0] = -1.0F;
        call_csyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "csyrfsx_ quick return succeeds");
        ASSERT_EQ_FLT(tc.rcond, 1.0F, 0.0F, "csyrfsx_ quick return reports unit RCOND");
        ASSERT_EQ_FLT(tc.berr[0], 0.0F, 0.0F, "csyrfsx_ quick return zeroes BERR");
        ASSERT_EQ_FLT(tc.err_bnds_norm[0], 1.0F, 0.0F, "csyrfsx_ quick return seeds normwise bound");
        ASSERT_EQ_FLT(tc.err_bnds_comp[0], 1.0F, 0.0F, "csyrfsx_ quick return seeds componentwise bound");
    }

    TEST_CASE("Leaves an exact 1x1 solution unchanged");
    {
        csyrfsx_case_t tc;

        init_valid_csyrfsx_case(&tc);
        call_csyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "csyrfsx_ exact 1x1 succeeds");
        ASSERT_EQ_FLT(csyrfsx_real(tc.x[0]), 2.0F, 1.0e-6F, "csyrfsx_ preserves the exact real part");
        ASSERT_EQ_FLT(csyrfsx_imag(tc.x[0]), 0.0F, 1.0e-6F, "csyrfsx_ preserves the exact imaginary part");
        ASSERT_EQ_FLT(tc.berr[0], 0.0F, 1.0e-6F, "csyrfsx_ reports zero backward error for exact solve");
        ASSERT_EQ_FLT(tc.err_bnds_norm[0], 0.0F, 1.0e-6F, "csyrfsx_ reports zero normwise bound for exact solve");
        ASSERT_EQ_FLT(tc.err_bnds_comp[0], 0.0F, 1.0e-6F, "csyrfsx_ reports zero componentwise bound for exact solve");
    }

    TEST_CASE("Refines an inexact 1x1 solution");
    {
        csyrfsx_case_t tc;

        init_valid_csyrfsx_case(&tc);
        tc.x[0] = make_csyrfsx_complex(1.0F, 0.0F);
        call_csyrfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "csyrfsx_ inexact 1x1 succeeds");
        ASSERT_EQ_FLT(csyrfsx_real(tc.x[0]), 2.0F, 1.0e-6F, "csyrfsx_ applies one refinement step to the real part");
        ASSERT_EQ_FLT(csyrfsx_imag(tc.x[0]), 0.0F, 1.0e-6F, "csyrfsx_ keeps the imaginary part stable");
        ASSERT_TRUE(tc.berr[0] > 0.0F, "csyrfsx_ reports positive backward error for inexact input");
        ASSERT_TRUE(tc.err_bnds_norm[0] >= 0.0F, "csyrfsx_ reports nonnegative normwise bound");
        ASSERT_TRUE(tc.err_bnds_comp[0] >= 0.0F, "csyrfsx_ reports nonnegative componentwise bound");
    }
}

int main(void) {
    srand(42);
    test_csyrfsx_basic();
    print_test_summary("csyrfsx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
