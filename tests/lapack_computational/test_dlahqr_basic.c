#include "../test_common.h"
#include <math.h>

extern void dlahqr_(char *job, char *compz, int *n, int *ilo, int *ihi, double *h, int *ldh, double *wr, double *wi,
                    int *iloz, int *ihiz, double *z, int *ldz, int *info);

static void assert_identity_matrix_2x2(const double *z, int ldz, const char *label) {
    ASSERT_EQ_DBL(z[0], 1.0, 1.0e-12, label);
    ASSERT_EQ_DBL(z[1], 0.0, 1.0e-12, label);
    ASSERT_EQ_DBL(z[ldz], 0.0, 1.0e-12, label);
    ASSERT_EQ_DBL(z[ldz + 1], 1.0, 1.0e-12, label);
}

static void test_dlahqr_1x1(void) {
    TEST_CASE("1x1 Hessenberg QR step extracts eigenvalue");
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
        double h[1] = {4.0};
        double wr[1] = {0.0};
        double wi[1] = {1.0};
        double z[1] = {0.0};

        dlahqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, wr, wi, &iloz, &ihiz, z, &ldz, &info);

        ASSERT_EQ_INT(0, info, "dlahqr info");
        ASSERT_EQ_DBL(wr[0], 4.0, 1.0e-12, "eigenvalue real part");
        ASSERT_EQ_DBL(wi[0], 0.0, 1.0e-12, "eigenvalue imaginary part");
        ASSERT_EQ_DBL(z[0], 1.0, 1.0e-12, "identity z");
    }
}

static void test_dlahqr_quick_return(void) {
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
        double h[1] = {7.0};
        double wr[1] = {-3.0};
        double wi[1] = {2.0};
        double z[1] = {5.0};

        dlahqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, wr, wi, &iloz, &ihiz, z, &ldz, &info);

        ASSERT_EQ_INT(0, info, "quick return info");
        ASSERT_EQ_DBL(wr[0], -3.0, 1.0e-12, "quick return wr unchanged");
        ASSERT_EQ_DBL(wi[0], 2.0, 1.0e-12, "quick return wi unchanged");
        ASSERT_EQ_DBL(z[0], 5.0, 1.0e-12, "quick return z unchanged");
    }
}

static void test_dlahqr_upper_triangular_2x2(void) {
    TEST_CASE("2x2 upper triangular Hessenberg keeps real diagonal eigenvalues");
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
        double h[4] = {2.0, 0.0, 0.75, 5.0};
        double wr[2] = {0.0, 0.0};
        double wi[2] = {0.0, 0.0};
        double z[4] = {0.0, 0.0, 0.0, 0.0};

        dlahqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, wr, wi, &iloz, &ihiz, z, &ldz, &info);

        ASSERT_EQ_INT(0, info, "2x2 triangular info");
        ASSERT_TRUE(((fabs(wr[0] - 2.0) <= 1.0e-12) && (fabs(wr[1] - 5.0) <= 1.0e-12)) ||
                        ((fabs(wr[0] - 5.0) <= 1.0e-12) && (fabs(wr[1] - 2.0) <= 1.0e-12)),
                    "2x2 triangular real eigenvalues");
        ASSERT_EQ_DBL(wi[0], 0.0, 1.0e-12, "2x2 triangular wi[0]");
        ASSERT_EQ_DBL(wi[1], 0.0, 1.0e-12, "2x2 triangular wi[1]");
        assert_identity_matrix_2x2(z, ldz, "2x2 triangular identity z");
    }
}

static void test_dlahqr_complex_pair_2x2(void) {
    TEST_CASE("2x2 Hessenberg with rotation block returns complex-conjugate pair");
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
        double h[4] = {0.0, 1.0, -1.0, 0.0};
        double wr[2] = {0.0, 0.0};
        double wi[2] = {0.0, 0.0};
        double z[4] = {9.0, 9.0, 9.0, 9.0};

        dlahqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, wr, wi, &iloz, &ihiz, z, &ldz, &info);

        ASSERT_EQ_INT(0, info, "2x2 rotation info");
        ASSERT_EQ_DBL(wr[0], 0.0, 1.0e-12, "2x2 rotation wr[0]");
        ASSERT_EQ_DBL(wr[1], 0.0, 1.0e-12, "2x2 rotation wr[1]");
        ASSERT_EQ_DBL(fabs(wi[0]), 1.0, 1.0e-12, "2x2 rotation |wi[0]|");
        ASSERT_EQ_DBL(wi[0] + wi[1], 0.0, 1.0e-12, "2x2 rotation conjugate pair");
    }
}

static void test_dlahqr_invalid_ldh(void) {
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
        double h[2] = {0.0, 0.0};
        double wr[2] = {0.0, 0.0};
        double wi[2] = {0.0, 0.0};
        double z[1] = {0.0};

        dlahqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, wr, wi, &iloz, &ihiz, z, &ldz, &info);

        ASSERT_EQ_INT(-7, info, "invalid ldh info");
    }
}

static void test_dlahqr_invalid_ldz(void) {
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
        double h[4] = {0.0, 0.0, 0.0, 0.0};
        double wr[2] = {0.0, 0.0};
        double wi[2] = {0.0, 0.0};
        double z[2] = {0.0, 0.0};

        dlahqr_(&job, &compz, &n, &ilo, &ihi, h, &ldh, wr, wi, &iloz, &ihiz, z, &ldz, &info);

        ASSERT_EQ_INT(-13, info, "invalid ldz info");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("dlahqr_ basic");
    test_dlahqr_1x1();
    test_dlahqr_quick_return();
    test_dlahqr_upper_triangular_2x2();
    test_dlahqr_complex_pair_2x2();
    test_dlahqr_invalid_ldh();
    test_dlahqr_invalid_ldz();
    print_test_summary("dlahqr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
