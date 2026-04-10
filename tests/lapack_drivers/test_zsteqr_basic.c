#include "../test_common.h"

#include <math.h>
#include <stdio.h>

extern void zsteqr_(char *compz, int *n, double *d, double *e, double _Complex *z, int *ldz, double *work, int *info);

static double _Complex make_complex_d(double real, double imag) {
    double _Complex value = 0.0;
    __real__ value = real;
    __imag__ value = imag;
    return value;
}

static void test_zsteqr_basic(void) {
    TEST_SUITE("zsteqr_ basic");

    TEST_CASE("Invalid compz returns argument error");
    {
        char compz = 'X';
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        double _Complex z[4] = {0.0};
        int ldz = 2;
        double work[8] = {0.0};
        int info = 0;

        zsteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, -1, "zsteqr rejects invalid compz");
    }

    TEST_CASE("Negative n returns argument error");
    {
        char compz = 'N';
        int n = -1;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double _Complex z[1] = {0.0};
        int ldz = 1;
        double work[4] = {0.0};
        int info = 0;

        zsteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, -2, "zsteqr rejects negative n");
    }

    TEST_CASE("Invalid ldz returns argument error when vectors requested");
    {
        char compz = 'I';
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        double _Complex z[2] = {0.0};
        int ldz = 1;
        double work[8] = {0.0};
        int info = 0;

        zsteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, -6, "zsteqr validates ldz");
    }

    TEST_CASE("n=0 quick return succeeds");
    {
        char compz = 'N';
        int n = 0;
        double d[1] = {123.0};
        double e[1] = {456.0};
        double _Complex z[1] = {789.0};
        int ldz = 1;
        double work[4] = {0.0};
        int info = -9;

        zsteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, 0, "zsteqr n=0 info");
    }

    TEST_CASE("COMPZ N computes ascending eigenvalues");
    {
        char compz = 'N';
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        double _Complex z[1] = {0.0};
        int ldz = 1;
        double work[8] = {0.0};
        int info = 0;

        zsteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, 0, "zsteqr eigenvalue-only info");
        ASSERT_EQ_DBL(d[0], 1.0, 1.0E-12, "zsteqr smallest eigenvalue first");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0E-12, "zsteqr second eigenvalue");
    }

    TEST_CASE("COMPZ I returns orthonormal complex eigenvectors of tridiagonal matrix");
    {
        char compz = 'I';
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        double _Complex z[4] = {0.0};
        int ldz = 2;
        double work[8] = {0.0};
        int info = 0;
        const double _Complex matrix[4] = {2.0, 1.0, 1.0, 2.0};
        double norm_sq0 = 0.0;
        double norm_sq1 = 0.0;
        double dot_real = 0.0;
        double dot_imag = 0.0;
        double _Complex residual0 = 0.0;
        double _Complex residual1 = 0.0;

        zsteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, 0, "zsteqr compz I info");
        ASSERT_EQ_DBL(d[0], 1.0, 1.0E-12, "zsteqr compz I lambda 0");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0E-12, "zsteqr compz I lambda 1");

        norm_sq0 = ((__real__ z[0] * __real__ z[0]) + (__imag__ z[0] * __imag__ z[0]) +
                    (__real__ z[1] * __real__ z[1]) + (__imag__ z[1] * __imag__ z[1]));
        norm_sq1 = ((__real__ z[2] * __real__ z[2]) + (__imag__ z[2] * __imag__ z[2]) +
                    (__real__ z[3] * __real__ z[3]) + (__imag__ z[3] * __imag__ z[3]));
        dot_real = ((__real__ z[0] * __real__ z[2]) + (__imag__ z[0] * __imag__ z[2]) +
                    (__real__ z[1] * __real__ z[3]) + (__imag__ z[1] * __imag__ z[3]));
        dot_imag = ((__real__ z[0] * __imag__ z[2]) - (__imag__ z[0] * __real__ z[2]) +
                    (__real__ z[1] * __imag__ z[3]) - (__imag__ z[1] * __real__ z[3]));
        ASSERT_EQ_DBL(norm_sq0, 1.0, 1.0E-12, "zsteqr compz I norm 0");
        ASSERT_EQ_DBL(norm_sq1, 1.0, 1.0E-12, "zsteqr compz I norm 1");
        ASSERT_EQ_DBL(dot_real, 0.0, 1.0E-12, "zsteqr compz I orthogonal real");
        ASSERT_EQ_DBL(dot_imag, 0.0, 1.0E-12, "zsteqr compz I orthogonal imag");
        ASSERT_EQ_DBL(__imag__ z[0], 0.0, 1.0E-12, "zsteqr compz I imag 0");
        ASSERT_EQ_DBL(__imag__ z[3], 0.0, 1.0E-12, "zsteqr compz I imag 1");

        residual0 = (matrix[0] * z[0]) + (matrix[1] * z[1]) - (d[0] * z[0]);
        residual1 = (matrix[2] * z[0]) + (matrix[3] * z[1]) - (d[0] * z[1]);
        ASSERT_EQ_DBL(__real__ residual0, 0.0, 1.0E-12, "zsteqr compz I residual 0 real");
        ASSERT_EQ_DBL(__imag__ residual0, 0.0, 1.0E-12, "zsteqr compz I residual 0 imag");
        ASSERT_EQ_DBL(__real__ residual1, 0.0, 1.0E-12, "zsteqr compz I residual 1 real");
        ASSERT_EQ_DBL(__imag__ residual1, 0.0, 1.0E-12, "zsteqr compz I residual 1 imag");
        residual0 = (matrix[0] * z[2]) + (matrix[1] * z[3]) - (d[1] * z[2]);
        residual1 = (matrix[2] * z[2]) + (matrix[3] * z[3]) - (d[1] * z[3]);
        ASSERT_EQ_DBL(__real__ residual0, 0.0, 1.0E-12, "zsteqr compz I residual 2 real");
        ASSERT_EQ_DBL(__imag__ residual0, 0.0, 1.0E-12, "zsteqr compz I residual 2 imag");
        ASSERT_EQ_DBL(__real__ residual1, 0.0, 1.0E-12, "zsteqr compz I residual 3 real");
        ASSERT_EQ_DBL(__imag__ residual1, 0.0, 1.0E-12, "zsteqr compz I residual 3 imag");
    }

    TEST_CASE("COMPZ V propagates eigenvectors through complex input basis");
    {
        char compz = 'V';
        int n = 2;
        double d[2] = {2.0, 2.0};
        double e[1] = {1.0};
        double _Complex z[4] = {0.0};
        int ldz = 2;
        double work[8] = {0.0};
        int info = 0;
        const double _Complex matrix[4] = {2.0, make_complex_d(0.0, 1.0), make_complex_d(0.0, -1.0), 2.0};
        double norm_sq0 = 0.0;
        double norm_sq1 = 0.0;
        double dot_real = 0.0;
        double dot_imag = 0.0;
        double _Complex residual0 = 0.0;
        double _Complex residual1 = 0.0;

        z[0] = make_complex_d(0.0, 1.0);
        z[3] = 1.0;

        zsteqr_(&compz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, 0, "zsteqr compz V info");
        ASSERT_EQ_DBL(d[0], 1.0, 1.0E-12, "zsteqr compz V lambda 0");
        ASSERT_EQ_DBL(d[1], 3.0, 1.0E-12, "zsteqr compz V lambda 1");

        norm_sq0 = ((__real__ z[0] * __real__ z[0]) + (__imag__ z[0] * __imag__ z[0]) +
                    (__real__ z[1] * __real__ z[1]) + (__imag__ z[1] * __imag__ z[1]));
        norm_sq1 = ((__real__ z[2] * __real__ z[2]) + (__imag__ z[2] * __imag__ z[2]) +
                    (__real__ z[3] * __real__ z[3]) + (__imag__ z[3] * __imag__ z[3]));
        dot_real = ((__real__ z[0] * __real__ z[2]) + (__imag__ z[0] * __imag__ z[2]) +
                    (__real__ z[1] * __real__ z[3]) + (__imag__ z[1] * __imag__ z[3]));
        dot_imag = ((__real__ z[0] * __imag__ z[2]) - (__imag__ z[0] * __real__ z[2]) +
                    (__real__ z[1] * __imag__ z[3]) - (__imag__ z[1] * __real__ z[3]));
        ASSERT_EQ_DBL(norm_sq0, 1.0, 1.0E-12, "zsteqr compz V norm 0");
        ASSERT_EQ_DBL(norm_sq1, 1.0, 1.0E-12, "zsteqr compz V norm 1");
        ASSERT_EQ_DBL(dot_real, 0.0, 1.0E-12, "zsteqr compz V orthogonal real");
        ASSERT_EQ_DBL(dot_imag, 0.0, 1.0E-12, "zsteqr compz V orthogonal imag");

        residual0 = (matrix[0] * z[0]) + (matrix[1] * z[1]) - (d[0] * z[0]);
        residual1 = (matrix[2] * z[0]) + (matrix[3] * z[1]) - (d[0] * z[1]);
        ASSERT_EQ_DBL(__real__ residual0, 0.0, 1.0E-12, "zsteqr compz V residual 0 real");
        ASSERT_EQ_DBL(__imag__ residual0, 0.0, 1.0E-12, "zsteqr compz V residual 0 imag");
        ASSERT_EQ_DBL(__real__ residual1, 0.0, 1.0E-12, "zsteqr compz V residual 1 real");
        ASSERT_EQ_DBL(__imag__ residual1, 0.0, 1.0E-12, "zsteqr compz V residual 1 imag");
        residual0 = (matrix[0] * z[2]) + (matrix[1] * z[3]) - (d[1] * z[2]);
        residual1 = (matrix[2] * z[2]) + (matrix[3] * z[3]) - (d[1] * z[3]);
        ASSERT_EQ_DBL(__real__ residual0, 0.0, 1.0E-12, "zsteqr compz V residual 2 real");
        ASSERT_EQ_DBL(__imag__ residual0, 0.0, 1.0E-12, "zsteqr compz V residual 2 imag");
        ASSERT_EQ_DBL(__real__ residual1, 0.0, 1.0E-12, "zsteqr compz V residual 3 real");
        ASSERT_EQ_DBL(__imag__ residual1, 0.0, 1.0E-12, "zsteqr compz V residual 3 imag");
    }
}

int main(void) {
    srand(42);
    test_zsteqr_basic();
    print_test_summary("zsteqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
