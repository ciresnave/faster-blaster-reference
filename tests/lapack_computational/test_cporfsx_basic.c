/* Deterministic tests for cporfsx_. */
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
} cporfsx_case_t;

static float _Complex make_cporfsx_complex(float real_part, float imag_part) {
    float _Complex value = 0.0F;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static float cporfsx_real(float _Complex value) {
    return __real__ value;
}

static float cporfsx_imag(float _Complex value) {
    return __imag__ value;
}

static void init_valid_cporfsx_case(cporfsx_case_t *tc) {
    *tc = (cporfsx_case_t){
        .uplo = 'L',
        .equed = 'N',
        .n = 1,
        .nrhs = 1,
        .lda = 1,
        .ldaf = 1,
        .ldb = 1,
        .ldx = 1,
        .a = {make_cporfsx_complex(4.0F, 0.0F)},
        .af = {make_cporfsx_complex(2.0F, 0.0F)},
        .s = {1.0F},
        .b = {make_cporfsx_complex(8.0F, 0.0F)},
        .x = {make_cporfsx_complex(2.0F, 0.0F)},
        .rcond = 0.0F,
        .berr = {0.0F},
        .n_err_bnds = 1,
        .err_bnds_norm = {0.0F},
        .err_bnds_comp = {0.0F},
        .n_params = 0,
        .params = {0.0F},
        .work = {make_cporfsx_complex(0.0F, 0.0F), make_cporfsx_complex(0.0F, 0.0F),
                 make_cporfsx_complex(0.0F, 0.0F), make_cporfsx_complex(0.0F, 0.0F)},
        .rwork = {0.0F, 0.0F, 0.0F, 0.0F},
        .info = -1,
    };
}

static void call_cporfsx(cporfsx_case_t *tc) {
    cporfsx_(&tc->uplo, &tc->equed, &tc->n, &tc->nrhs, tc->a, &tc->lda, tc->af, &tc->ldaf, tc->s, tc->b, &tc->ldb,
             tc->x, &tc->ldx, &tc->rcond, tc->berr, &tc->n_err_bnds, tc->err_bnds_norm, tc->err_bnds_comp,
             &tc->n_params, tc->params, tc->work, tc->rwork, &tc->info);
}

static void test_cporfsx_basic(void) {
    TEST_SUITE("cporfsx_ basic");

    TEST_CASE("Rejects invalid UPLO");
    {
        cporfsx_case_t tc;

        init_valid_cporfsx_case(&tc);
        tc.uplo = 'Q';
        call_cporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -1, "cporfsx_ rejects unsupported UPLO");
    }

    TEST_CASE("Rejects invalid EQUED");
    {
        cporfsx_case_t tc;

        init_valid_cporfsx_case(&tc);
        tc.equed = 'Q';
        call_cporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -2, "cporfsx_ rejects unsupported EQUED");
    }

    TEST_CASE("Rejects negative N");
    {
        cporfsx_case_t tc;

        init_valid_cporfsx_case(&tc);
        tc.n = -1;
        call_cporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -3, "cporfsx_ rejects negative N");
    }

    TEST_CASE("Rejects negative NRHS");
    {
        cporfsx_case_t tc;

        init_valid_cporfsx_case(&tc);
        tc.nrhs = -1;
        call_cporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -4, "cporfsx_ rejects negative NRHS");
    }

    TEST_CASE("Rejects short LDA");
    {
        cporfsx_case_t tc;

        init_valid_cporfsx_case(&tc);
        tc.lda = 0;
        call_cporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -6, "cporfsx_ rejects short LDA");
    }

    TEST_CASE("Rejects short LDAF");
    {
        cporfsx_case_t tc;

        init_valid_cporfsx_case(&tc);
        tc.ldaf = 0;
        call_cporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -8, "cporfsx_ rejects short LDAF");
    }

    TEST_CASE("Rejects short LDB");
    {
        cporfsx_case_t tc;

        init_valid_cporfsx_case(&tc);
        tc.ldb = 0;
        tc.x[0] = make_cporfsx_complex(123.0F, -7.0F);
        call_cporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -11, "cporfsx_ rejects short LDB");
        ASSERT_EQ_FLT(cporfsx_real(tc.x[0]), 123.0F, 0.0F, "cporfsx_ leaves X.real unchanged on LDB error");
        ASSERT_EQ_FLT(cporfsx_imag(tc.x[0]), -7.0F, 0.0F, "cporfsx_ leaves X.imag unchanged on LDB error");
    }

    TEST_CASE("Rejects short LDX");
    {
        cporfsx_case_t tc;

        init_valid_cporfsx_case(&tc);
        tc.ldx = 0;
        tc.x[0] = make_cporfsx_complex(-77.0F, 5.0F);
        call_cporfsx(&tc);

        ASSERT_EQ_INT(tc.info, -13, "cporfsx_ rejects short LDX");
        ASSERT_EQ_FLT(cporfsx_real(tc.x[0]), -77.0F, 0.0F, "cporfsx_ leaves X.real unchanged on LDX error");
        ASSERT_EQ_FLT(cporfsx_imag(tc.x[0]), 5.0F, 0.0F, "cporfsx_ leaves X.imag unchanged on LDX error");
    }

    TEST_CASE("Quick return sets success defaults");
    {
        cporfsx_case_t tc;

        init_valid_cporfsx_case(&tc);
        tc.n = 0;
        tc.rcond = -1.0F;
        tc.berr[0] = -1.0F;
        tc.err_bnds_norm[0] = -1.0F;
        tc.err_bnds_comp[0] = -1.0F;
        call_cporfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "cporfsx_ quick return succeeds");
        ASSERT_EQ_FLT(tc.rcond, 1.0F, 0.0F, "cporfsx_ quick return reports unit RCOND");
        ASSERT_EQ_FLT(tc.berr[0], 0.0F, 0.0F, "cporfsx_ quick return zeroes BERR");
        ASSERT_EQ_FLT(tc.err_bnds_norm[0], 1.0F, 0.0F, "cporfsx_ quick return seeds normwise bound");
        ASSERT_EQ_FLT(tc.err_bnds_comp[0], 1.0F, 0.0F, "cporfsx_ quick return seeds componentwise bound");
    }

    TEST_CASE("Leaves an exact 1x1 solution unchanged");
    {
        cporfsx_case_t tc;

        init_valid_cporfsx_case(&tc);
        call_cporfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "cporfsx_ exact 1x1 succeeds");
        ASSERT_EQ_FLT(cporfsx_real(tc.x[0]), 2.0F, 1.0e-6F, "cporfsx_ preserves the exact real part");
        ASSERT_EQ_FLT(cporfsx_imag(tc.x[0]), 0.0F, 1.0e-6F, "cporfsx_ preserves the exact imaginary part");
        ASSERT_EQ_FLT(tc.berr[0], 0.0F, 1.0e-6F, "cporfsx_ reports zero backward error for exact solve");
        ASSERT_EQ_FLT(tc.err_bnds_norm[0], 0.0F, 1.0e-6F, "cporfsx_ reports zero normwise bound for exact solve");
        ASSERT_EQ_FLT(tc.err_bnds_comp[0], 0.0F, 1.0e-6F, "cporfsx_ reports zero componentwise bound for exact solve");
    }

    TEST_CASE("Refines an inexact 1x1 solution");
    {
        cporfsx_case_t tc;

        init_valid_cporfsx_case(&tc);
        tc.x[0] = make_cporfsx_complex(1.0F, 0.0F);
        call_cporfsx(&tc);

        ASSERT_EQ_INT(tc.info, 0, "cporfsx_ inexact 1x1 succeeds");
        ASSERT_EQ_FLT(cporfsx_real(tc.x[0]), 2.0F, 1.0e-6F, "cporfsx_ applies one refinement step to the real part");
        ASSERT_EQ_FLT(cporfsx_imag(tc.x[0]), 0.0F, 1.0e-6F, "cporfsx_ keeps the imaginary part stable");
        ASSERT_TRUE(tc.berr[0] > 0.0F, "cporfsx_ reports positive backward error for inexact input");
        ASSERT_TRUE(tc.err_bnds_norm[0] >= 0.0F, "cporfsx_ reports nonnegative normwise bound");
        ASSERT_TRUE(tc.err_bnds_comp[0] >= 0.0F, "cporfsx_ reports nonnegative componentwise bound");
    }
}

int main(void) {
    srand(42);
    test_cporfsx_basic();
    print_test_summary("cporfsx_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
