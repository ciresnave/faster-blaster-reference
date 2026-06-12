#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>

static double _Complex make_zc(double real, double imag) {
    return real + (imag * _Complex_I);
}

static double zc_abs(double _Complex value) {
    return cabs(value);
}

static void assert_identity_matrix_2x2(const double _Complex *z, int ldz, const char *label) {
    ASSERT_EQ_DBL(zc_abs(z[0] - make_zc(1.0, 0.0)), 0.0, 1.0e-12, label);
    ASSERT_EQ_DBL(zc_abs(z[1]), 0.0, 1.0e-12, label);
    ASSERT_EQ_DBL(zc_abs(z[ldz]), 0.0, 1.0e-12, label);
    ASSERT_EQ_DBL(zc_abs(z[ldz + 1] - make_zc(1.0, 0.0)), 0.0, 1.0e-12, label);
}

static void assert_unordered_pair(double _Complex first, double _Complex second, double _Complex expected_first,
                                  double _Complex expected_second, const char *label) {
    double forward = fmax(zc_abs(first - expected_first), zc_abs(second - expected_second));
    double reverse = fmax(zc_abs(first - expected_second), zc_abs(second - expected_first));

    ASSERT_EQ_DBL(fmin(forward, reverse), 0.0, 1.0e-12, label);
}

static void test_zlahqr_1x1(void) {
    TEST_CASE("1x1 complex Hessenberg QR step extracts eigenvalue");
    {
        char job = 'E';
        char compz = 'I';
        int n = 1;
        int ilo = 1;
        int ihi = 1;
        int ldh = 1;
        int iloz = 1;
        int ihiz = 1;
        int ldz = 1;
        int info = -1;
        double _Complex h[1] = {make_zc(4.0, 0.0)};
        double _Complex w[1] = {make_zc(0.0, 0.0)};
        double _Complex z[1] = {make_zc(0.0, 0.0)};

        zlahqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, w, &iloz, &ihiz, z, &ldz, &info);

        ASSERT_EQ_INT(0, info, "zlahqr info");
        ASSERT_EQ_DBL(zc_abs(w[0] - make_zc(4.0, 0.0)), 0.0, 1.0e-12, "1x1 eigenvalue");
        ASSERT_EQ_DBL(zc_abs(z[0] - make_zc(1.0, 0.0)), 0.0, 1.0e-12, "1x1 identity z");
    }
}

static void test_zlahqr_quick_return(void) {
    TEST_CASE("n=0 quick return leaves outputs unchanged");
    {
        char job = 'E';
        char compz = 'N';
        int n = 0;
        int ilo = 1;
        int ihi = 0;
        int ldh = 1;
        int iloz = 1;
        int ihiz = 0;
        int ldz = 1;
        int info = -1;
        double _Complex h[1] = {make_zc(7.0, 0.0)};
        double _Complex w[1] = {make_zc(-3.0, 2.0)};
        double _Complex z[1] = {make_zc(5.0, -1.0)};

        zlahqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, w, &iloz, &ihiz, z, &ldz, &info);

        ASSERT_EQ_INT(0, info, "quick return info");
        ASSERT_EQ_DBL(zc_abs(w[0] - make_zc(-3.0, 2.0)), 0.0, 1.0e-12, "quick return w unchanged");
        ASSERT_EQ_DBL(zc_abs(z[0] - make_zc(5.0, -1.0)), 0.0, 1.0e-12, "quick return z unchanged");
    }
}

static void test_zlahqr_upper_triangular_2x2(void) {
    TEST_CASE("2x2 upper triangular complex Hessenberg keeps diagonal eigenvalues");
    {
        char job = 'E';
        char compz = 'I';
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        int ldh = 2;
        int iloz = 1;
        int ihiz = 2;
        int ldz = 2;
        int info = -1;
        double _Complex h[4] = {make_zc(2.0, 1.0), make_zc(0.0, 0.0), make_zc(0.5, -0.25), make_zc(-1.0, 3.0)};
        double _Complex w[2] = {make_zc(0.0, 0.0), make_zc(0.0, 0.0)};
        double _Complex z[4] = {make_zc(0.0, 0.0), make_zc(0.0, 0.0), make_zc(0.0, 0.0), make_zc(0.0, 0.0)};

        zlahqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, w, &iloz, &ihiz, z, &ldz, &info);

        ASSERT_EQ_INT(0, info, "2x2 triangular info");
        assert_unordered_pair(w[0], w[1], make_zc(2.0, 1.0), make_zc(-1.0, 3.0), "2x2 triangular eigenvalues");
        assert_identity_matrix_2x2(z, ldz, "2x2 triangular identity z");
    }
}

static void test_zlahqr_coupled_2x2(void) {
    TEST_CASE("2x2 complex Hessenberg with coupled entries returns correct eigenvalues");
    {
        char job = 'E';
        char compz = 'N';
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        int ldh = 2;
        int iloz = 1;
        int ihiz = 2;
        int ldz = 2;
        int info = -1;
        double _Complex h[4] = {make_zc(0.0, 0.0), make_zc(1.0, 0.0), make_zc(-1.0, 0.0), make_zc(0.0, 0.0)};
        double _Complex w[2] = {make_zc(0.0, 0.0), make_zc(0.0, 0.0)};
        double _Complex z[4] = {make_zc(9.0, 0.0), make_zc(9.0, 0.0), make_zc(9.0, 0.0), make_zc(9.0, 0.0)};

        zlahqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, w, &iloz, &ihiz, z, &ldz, &info);

        ASSERT_EQ_INT(0, info, "2x2 coupled info");
        assert_unordered_pair(w[0], w[1], make_zc(0.0, 1.0), make_zc(0.0, -1.0), "2x2 coupled eigenvalues");
    }
}

static void test_zlahqr_invalid_ldh(void) {
    TEST_CASE("Invalid leading dimension reports argument 7");
    {
        char job = 'E';
        char compz = 'N';
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        int ldh = 1;
        int iloz = 1;
        int ihiz = 2;
        int ldz = 1;
        int info = 0;
        double _Complex h[2] = {make_zc(0.0, 0.0), make_zc(0.0, 0.0)};
        double _Complex w[2] = {make_zc(0.0, 0.0), make_zc(0.0, 0.0)};
        double _Complex z[1] = {make_zc(0.0, 0.0)};

        zlahqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, w, &iloz, &ihiz, z, &ldz, &info);

        ASSERT_EQ_INT(-7, info, "invalid ldh info");
    }
}

static void test_zlahqr_invalid_ldz(void) {
    TEST_CASE("Invalid leading dimension for Z reports argument 13");
    {
        char job = 'E';
        char compz = 'I';
        int n = 2;
        int ilo = 1;
        int ihi = 2;
        int ldh = 2;
        int iloz = 1;
        int ihiz = 2;
        int ldz = 1;
        int info = 0;
        double _Complex h[4] = {make_zc(0.0, 0.0), make_zc(0.0, 0.0), make_zc(0.0, 0.0), make_zc(0.0, 0.0)};
        double _Complex w[2] = {make_zc(0.0, 0.0), make_zc(0.0, 0.0)};
        double _Complex z[2] = {make_zc(0.0, 0.0), make_zc(0.0, 0.0)};

        zlahqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, w, &iloz, &ihiz, z, &ldz, &info);

        ASSERT_EQ_INT(-13, info, "invalid ldz info");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("zlahqr_ basic");
    test_zlahqr_1x1();
    test_zlahqr_quick_return();
    test_zlahqr_upper_triangular_2x2();
    test_zlahqr_coupled_2x2();
    test_zlahqr_invalid_ldh();
    test_zlahqr_invalid_ldz();
    print_test_summary("zlahqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
