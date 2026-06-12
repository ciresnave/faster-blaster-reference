/* Sanity coverage for packed complex symmetric expert drivers. */
#include "../test_common.h"

extern void cspsvx_(char *fact, char *uplo, int *n, int *nrhs, float _Complex *ap, float _Complex *afp, int *ipiv,
                    float _Complex *b, int *ldb, float _Complex *x, int *ldx, float *rcond, float *ferr, float *berr,
                    float _Complex *work, float *rwork, int *info);
extern void zspsvx_(char *fact, char *uplo, int *n, int *nrhs, double _Complex *ap, double _Complex *afp, int *ipiv,
                    double _Complex *b, int *ldb, double _Complex *x, int *ldx, double *rcond, double *ferr,
                    double *berr, double _Complex *work, double *rwork, int *info);

static float _Complex make_complex_float(float real_part, float imag_part) {
    float _Complex value = 0.0F;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static double _Complex make_complex_double(double real_part, double imag_part) {
    double _Complex value = 0.0;

    __real__ value = real_part;
    __imag__ value = imag_part;
    return value;
}

static void test_packed_solvers_ref_basic(void) {
    TEST_SUITE("packed symmetric expert drivers");

    TEST_CASE("cspsvx_ solves a representative lower-packed system");
    {
        char fact = 'N';
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        float _Complex ap[3] = {
            make_complex_float(4.0F, 0.0F),
            make_complex_float(1.0F, 1.0F),
            make_complex_float(3.0F, 0.0F),
        };
        float _Complex afp[3] = {0};
        float _Complex b[2] = {
            make_complex_float(7.0F, 1.0F),
            make_complex_float(7.0F, -2.0F),
        };
        float _Complex x[2] = {0};
        float rcond = 0.0F;
        float ferr[1] = {0.0F};
        float berr[1] = {0.0F};
        float _Complex work[4] = {0};
        float rwork[2] = {0.0F, 0.0F};

        cspsvx_(&fact, &uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "cspsvx_ returned 0");
        ASSERT_EQ_FLT(__real__ x[0], 1.0F, 1.0e-5F, "cspsvx_ solution[0] real");
        ASSERT_EQ_FLT(__imag__ x[0], 0.0F, 1.0e-5F, "cspsvx_ solution[0] imag");
        ASSERT_EQ_FLT(__real__ x[1], 2.0F, 1.0e-5F, "cspsvx_ solution[1] real");
        ASSERT_EQ_FLT(__imag__ x[1], -1.0F, 1.0e-5F, "cspsvx_ solution[1] imag");
    }

    TEST_CASE("zspsvx_ solves a representative lower-packed system");
    {
        char fact = 'N';
        char uplo = 'L';
        int n = 2;
        int nrhs = 1;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        double _Complex ap[3] = {
            make_complex_double(4.0, 0.0),
            make_complex_double(1.0, 1.0),
            make_complex_double(3.0, 0.0),
        };
        double _Complex afp[3] = {0};
        double _Complex b[2] = {
            make_complex_double(7.0, 1.0),
            make_complex_double(7.0, -2.0),
        };
        double _Complex x[2] = {0};
        double rcond = 0.0;
        double ferr[1] = {0.0};
        double berr[1] = {0.0};
        double _Complex work[4] = {0};
        double rwork[2] = {0.0, 0.0};

        zspsvx_(&fact, &uplo, &n, &nrhs, ap, afp, ipiv, b, &ldb, x, &ldx, &rcond, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(info, 0, "zspsvx_ returned 0");
        ASSERT_EQ_DBL(__real__ x[0], 1.0, 1.0e-12, "zspsvx_ solution[0] real");
        ASSERT_EQ_DBL(__imag__ x[0], 0.0, 1.0e-12, "zspsvx_ solution[0] imag");
        ASSERT_EQ_DBL(__real__ x[1], 2.0, 1.0e-12, "zspsvx_ solution[1] real");
        ASSERT_EQ_DBL(__imag__ x[1], -1.0, 1.0e-12, "zspsvx_ solution[1] imag");
    }
}

int main(void) {
    srand(42);
    test_packed_solvers_ref_basic();
    print_test_summary("packed_solvers_ref_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
