/* Deterministic edge-case tests for ctrsen_. */
#include "../test_common.h"

extern void ctrsen_(const char *compq, const char *select, const int *n, float _Complex *t, const int *ldt,
                    float _Complex *q, const int *ldq, float _Complex *w, int *m, float *s, float *sep,
                    float _Complex *work, const int *lwork, int *iwork, const int *liwork, int *info);

static float _Complex make_cf(float real, float imag) {
    float _Complex value = 0.0F;
    __real__(value) = real;
    __imag__(value) = imag;
    return value;
}

static void test_ctrsen_basic(void) {
    TEST_SUITE("ctrsen_ basic");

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
        float _Complex t[1] = {make_cf(0.0F, 0.0F)};
        float _Complex q[1] = {make_cf(0.0F, 0.0F)};
        float _Complex w[1] = {make_cf(0.0F, 0.0F)};
        float s = 0.0F;
        float sep = 0.0F;
        float _Complex work[1] = {0.0F};
        ctrsen_(&compq, &select, &n, t, &ldt, q, &ldq, w, &m, &s, &sep, work, &lwork, &iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -1, "ctrsen_ rejects invalid compq");

        compq = 'N';
        n = -1;
        info = 0;
        ctrsen_(&compq, &select, &n, t, &ldt, q, &ldq, w, &m, &s, &sep, work, &lwork, &iwork, &liwork, &info);
        ASSERT_EQ_INT(info, -3, "ctrsen_ rejects negative n");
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
        float _Complex t[1] = {make_cf(3.0F, -2.0F)};
        float _Complex q[1] = {make_cf(0.0F, 0.0F)};
        float _Complex w[1] = {make_cf(0.0F, 0.0F)};
        float s = 0.0F;
        float sep = 0.0F;
        float _Complex work[1] = {0.0F};

        ctrsen_(&compq, &select, &n, t, &ldt, q, &ldq, w, &m, &s, &sep, work, &lwork, &iwork, &liwork, &info);
        ASSERT_EQ_INT(info, 0, "ctrsen_ accepts 1x1 input");
        ASSERT_EQ_INT(m, 1, "ctrsen_ reports one selected block in the stub path");
        ASSERT_EQ_FLT(__real__ w[0], 3.0F, 1.0e-6F, "ctrsen_ copies the Schur diagonal real part into w");
        ASSERT_EQ_FLT(__imag__ w[0], -2.0F, 1.0e-6F, "ctrsen_ copies the Schur diagonal imaginary part into w");
        ASSERT_EQ_FLT(s, 1.0F, 1.0e-6F, "ctrsen_ returns unit reciprocal condition number placeholder");
        ASSERT_EQ_FLT(sep, 1.0F, 1.0e-6F, "ctrsen_ returns unit separation placeholder");
        ASSERT_EQ_FLT(__real__ q[0], 1.0F, 1.0e-6F, "ctrsen_ initializes Q real part to identity when compq='V'");
        ASSERT_EQ_FLT(__imag__ q[0], 0.0F, 1.0e-6F, "ctrsen_ initializes Q imaginary part to identity when compq='V'");
    }
}

int main(void) {
    test_ctrsen_basic();
    print_test_summary("ctrsen_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
