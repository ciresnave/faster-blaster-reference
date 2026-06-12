#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>

static float _Complex make_cf(float real, float imag) {
    return real + (imag * _Complex_I);
}

static float cf_abs(float _Complex value) {
    return cabsf(value);
}

static void assert_identity_matrix_2x2(const float _Complex *z, int ldz, const char *label) {
    ASSERT_EQ_FLT(cf_abs(z[0] - make_cf(1.0F, 0.0F)), 0.0F, 1.0e-6F, label);
    ASSERT_EQ_FLT(cf_abs(z[1]), 0.0F, 1.0e-6F, label);
    ASSERT_EQ_FLT(cf_abs(z[ldz]), 0.0F, 1.0e-6F, label);
    ASSERT_EQ_FLT(cf_abs(z[ldz + 1] - make_cf(1.0F, 0.0F)), 0.0F, 1.0e-6F, label);
}

static void assert_unordered_pair(float _Complex first, float _Complex second, float _Complex expected_first,
                                  float _Complex expected_second, const char *label) {
    float forward = fmaxf(cf_abs(first - expected_first), cf_abs(second - expected_second));
    float reverse = fmaxf(cf_abs(first - expected_second), cf_abs(second - expected_first));

    ASSERT_EQ_FLT(fminf(forward, reverse), 0.0F, 1.0e-5F, label);
}

static void test_clahqr_1x1(void) {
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
        float _Complex h[1] = {make_cf(4.0F, 0.0F)};
        float _Complex w[1] = {make_cf(0.0F, 0.0F)};
        float _Complex z[1] = {make_cf(0.0F, 0.0F)};

        clahqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, w, &iloz, &ihiz, z, &ldz, &info);

        ASSERT_EQ_INT(0, info, "clahqr info");
        ASSERT_EQ_FLT(cf_abs(w[0] - make_cf(4.0F, 0.0F)), 0.0F, 1.0e-6F, "1x1 eigenvalue");
        ASSERT_EQ_FLT(cf_abs(z[0] - make_cf(1.0F, 0.0F)), 0.0F, 1.0e-6F, "1x1 identity z");
    }
}

static void test_clahqr_quick_return(void) {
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
        float _Complex h[1] = {make_cf(7.0F, 0.0F)};
        float _Complex w[1] = {make_cf(-3.0F, 2.0F)};
        float _Complex z[1] = {make_cf(5.0F, -1.0F)};

        clahqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, w, &iloz, &ihiz, z, &ldz, &info);

        ASSERT_EQ_INT(0, info, "quick return info");
        ASSERT_EQ_FLT(cf_abs(w[0] - make_cf(-3.0F, 2.0F)), 0.0F, 1.0e-6F, "quick return w unchanged");
        ASSERT_EQ_FLT(cf_abs(z[0] - make_cf(5.0F, -1.0F)), 0.0F, 1.0e-6F, "quick return z unchanged");
    }
}

static void test_clahqr_upper_triangular_2x2(void) {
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
        float _Complex h[4] = {make_cf(2.0F, 1.0F), make_cf(0.0F, 0.0F), make_cf(0.5F, -0.25F), make_cf(-1.0F, 3.0F)};
        float _Complex w[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex z[4] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};

        clahqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, w, &iloz, &ihiz, z, &ldz, &info);

        ASSERT_EQ_INT(0, info, "2x2 triangular info");
        assert_unordered_pair(w[0], w[1], make_cf(2.0F, 1.0F), make_cf(-1.0F, 3.0F), "2x2 triangular eigenvalues");
        assert_identity_matrix_2x2(z, ldz, "2x2 triangular identity z");
    }
}

static void test_clahqr_coupled_2x2(void) {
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
        float _Complex h[4] = {make_cf(0.0F, 0.0F), make_cf(1.0F, 0.0F), make_cf(-1.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex w[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex z[4] = {make_cf(9.0F, 0.0F), make_cf(9.0F, 0.0F), make_cf(9.0F, 0.0F), make_cf(9.0F, 0.0F)};

        clahqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, w, &iloz, &ihiz, z, &ldz, &info);

        ASSERT_EQ_INT(0, info, "2x2 coupled info");
        assert_unordered_pair(w[0], w[1], make_cf(0.0F, 1.0F), make_cf(0.0F, -1.0F), "2x2 coupled eigenvalues");
    }
}

static void test_clahqr_invalid_ldh(void) {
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
        float _Complex h[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex w[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex z[1] = {make_cf(0.0F, 0.0F)};

        clahqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, w, &iloz, &ihiz, z, &ldz, &info);

        ASSERT_EQ_INT(-7, info, "invalid ldh info");
    }
}

static void test_clahqr_invalid_ldz(void) {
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
        float _Complex h[4] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex w[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};
        float _Complex z[2] = {make_cf(0.0F, 0.0F), make_cf(0.0F, 0.0F)};

        clahqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, w, &iloz, &ihiz, z, &ldz, &info);

        ASSERT_EQ_INT(-13, info, "invalid ldz info");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("clahqr_ basic");
    test_clahqr_1x1();
    test_clahqr_quick_return();
    test_clahqr_upper_triangular_2x2();
    test_clahqr_coupled_2x2();
    test_clahqr_invalid_ldh();
    test_clahqr_invalid_ldz();
    print_test_summary("clahqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
