/* Deterministic edge-case tests for ztrsen_. */
#include "../test_common.h"

extern void ztrsen_(const char *compq, const char *select, const int *n, double _Complex *t, const int *ldt,
                    double _Complex *q, const int *ldq, double _Complex *w, int *m, double *s, double *sep,
                    double _Complex *work, const int *lwork, int *iwork, const int *liwork, int *info);

static double _Complex make_zc(double real, double imag) {
    double _Complex value = 0.0;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_ztrsen_basic(void) {
    TEST_SUITE("ztrsen_ basic");

    TEST_CASE("Rejects invalid compq and negative n");
    {
        char compq = 'X';
        char select = 'N';
        int n = 0;
        int ldt = 1;
        int ldq = 1;
        int m = -1;
        int lwork = 1;
        int iwork = 0;
        int liwork = 1;
        int info = 0;
        double _Complex t[1] = {make_zc(0.0, 0.0)};
        double _Complex q[1] = {make_zc(0.0, 0.0)};
        double _Complex w[1] = {make_zc(0.0, 0.0)};
        double s = 0.0;
        double sep = 0.0;
        double _Complex work[1] = {0.0};
        ztrsen_(&compq, &select, &n, t, &ldt, q, &ldq, w, &m, &s, &sep, work, &lwork, &iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "ztrsen_ rejects invalid compq");

        compq = 'N';
        n = -1;
        info = 0;
        ztrsen_(&compq, &select, &n, t, &ldt, q, &ldq, w, &m, &s, &sep, work, &lwork, &iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -3, "ztrsen_ rejects negative n");
    }

    TEST_CASE("1x1 case returns diagonal eigenvalue and identity Q");
    {
        char compq = 'V';
        char select = 'N';
        int n = 1;
        int ldt = 1;
        int ldq = 1;
        int m = -1;
        int lwork = 1;
        int iwork = 0;
        int liwork = 1;
        int info = -1;
        double _Complex t[1] = {make_zc(3.0, -2.0)};
        double _Complex q[1] = {make_zc(0.0, 0.0)};
        double _Complex w[1] = {make_zc(0.0, 0.0)};
        double s = 0.0;
        double sep = 0.0;
        double _Complex work[1] = {0.0};

        ztrsen_(&compq, &select, &n, t, &ldt, q, &ldq, w, &m, &s, &sep, work, &lwork, &iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ztrsen_ accepts 1x1 input");
        ASSERT_EQ_INT(m, 1, "ztrsen_ reports one selected block in the stub path");
        ASSERT_EQ_DBL(__real__ w[0], 3.0, 1.0e-12, "ztrsen_ copies the Schur diagonal real part into w");
        ASSERT_EQ_DBL(__imag__ w[0], -2.0, 1.0e-12, "ztrsen_ copies the Schur diagonal imaginary part into w");
        ASSERT_EQ_DBL(s, 1.0, 1.0e-12, "ztrsen_ returns unit reciprocal condition number placeholder");
        ASSERT_EQ_DBL(sep, 1.0, 1.0e-12, "ztrsen_ returns unit separation placeholder");
        ASSERT_EQ_DBL(__real__ q[0], 1.0, 1.0e-12, "ztrsen_ initializes Q real part to identity when compq='V'");
        ASSERT_EQ_DBL(__imag__ q[0], 0.0, 1.0e-12, "ztrsen_ initializes Q imaginary part to identity when compq='V'");
    }
}

int main(void) {
    test_ztrsen_basic();
    print_test_summary("ztrsen_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
