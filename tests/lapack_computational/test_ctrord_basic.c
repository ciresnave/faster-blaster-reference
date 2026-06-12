/* Deterministic tests for ctrord_. */
#include "../test_common.h"

extern void ctrord_(const char *compq, int (*select)(const float _Complex *), const int *n, float _Complex *t,
                    const int *ldt, float _Complex *q, const int *ldq, float _Complex *w, int *m, float *s, float *sep,
                    float _Complex *work, const int *lwork, int *info);

static int select_positive_real_c(const float _Complex *value) {
    return (__real__ * value) > 0.0F;
}

static float _Complex make_cf(float real_part, float imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static void test_ctrord_basic(void) {
    TEST_SUITE("ctrord_ basic");

    TEST_CASE("Rejects invalid compq");
    {
        char compq = 'X';
        int n = 0;
        int ldt = 1;
        int ldq = 1;
        int m = -1;
        int lwork = 1;
        int info = 0;
        float s = 0.0F;
        float sep = 0.0F;
        float _Complex t[1] = {0.0F};
        float _Complex q[1] = {0.0F};
        float _Complex w[1] = {0.0F};
        float _Complex work[1] = {0.0F};

        ctrord_(&compq, select_positive_real_c, &n, t, &ldt, q, &ldq, w, &m, &s, &sep, work, &lwork, &info);

        ASSERT_EQ_INT(info, -1, "ctrord invalid compq info");
    }

    TEST_CASE("Rejects negative n with backup-aligned info code");
    {
        char compq = 'N';
        int n = -1;
        int ldt = 1;
        int ldq = 1;
        int m = -1;
        int lwork = 1;
        int info = 0;
        float s = 0.0F;
        float sep = 0.0F;
        float _Complex t[1] = {0.0F};
        float _Complex q[1] = {0.0F};
        float _Complex w[1] = {0.0F};
        float _Complex work[1] = {0.0F};

        ctrord_(&compq, select_positive_real_c, &n, t, &ldt, q, &ldq, w, &m, &s, &sep, work, &lwork, &info);

        ASSERT_EQ_INT(info, -4, "ctrord negative n info");
    }

    TEST_CASE("Reorders selected eigenvalues to the front");
    {
        char compq = 'N';
        int n = 3;
        int ldt = 3;
        int ldq = 1;
        int m = 0;
        int lwork = 3;
        int info = 0;
        float s = 0.0F;
        float sep = 0.0F;
        float _Complex t[9] = {make_cf(-1.0F, 0.0F), 0.0F, 0.0F, 0.0F, make_cf(2.0F, 0.0F), 0.0F, 0.0F, 0.0F,
                               make_cf(3.0F, 0.0F)};
        float _Complex q[1] = {0.0F};
        float _Complex w[3] = {0.0F, 0.0F, 0.0F};
        float _Complex work[3] = {0.0F, 0.0F, 0.0F};

        ctrord_(&compq, select_positive_real_c, &n, t, &ldt, q, &ldq, w, &m, &s, &sep, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "ctrord reorder info");
        ASSERT_EQ_INT(m, 2, "ctrord selected count");
        ASSERT_EQ_FLT(__real__ w[0], 2.0F, 1.0E-6F, "ctrord first reordered eigenvalue");
        ASSERT_EQ_FLT(__real__ w[1], 3.0F, 1.0E-6F, "ctrord second reordered eigenvalue");
        ASSERT_EQ_FLT(__real__ w[2], -1.0F, 1.0E-6F, "ctrord trailing unselected eigenvalue");
        ASSERT_EQ_FLT(__real__ t[0], 2.0F, 1.0E-6F, "ctrord reordered T(0,0)");
        ASSERT_EQ_FLT(__real__ t[4], 3.0F, 1.0E-6F, "ctrord reordered T(1,1)");
        ASSERT_EQ_FLT(__real__ t[8], -1.0F, 1.0E-6F, "ctrord reordered T(2,2)");
        ASSERT_EQ_FLT(s, 1.0F, 1.0E-6F, "ctrord condition estimate s");
        ASSERT_EQ_FLT(sep, 1.0F, 1.0E-6F, "ctrord condition estimate sep");
    }

    TEST_CASE("Updates Q when reordering is requested");
    {
        char compq = 'V';
        int n = 2;
        int ldt = 2;
        int ldq = 2;
        int m = 0;
        int lwork = 2;
        int info = 0;
        float s = 0.0F;
        float sep = 0.0F;
        float _Complex t[4] = {make_cf(-2.0F, 0.0F), 0.0F, 0.0F, make_cf(3.0F, 0.0F)};
        float _Complex q[4] = {1.0F, 0.0F, 0.0F, 1.0F};
        float _Complex w[2] = {0.0F, 0.0F};
        float _Complex work[2] = {0.0F, 0.0F};

        ctrord_(&compq, select_positive_real_c, &n, t, &ldt, q, &ldq, w, &m, &s, &sep, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "ctrord Q update info");
        ASSERT_EQ_FLT(__real__ q[0], 0.0F, 1.0E-6F, "ctrord Q(0,0)");
        ASSERT_EQ_FLT(__real__ q[1], 1.0F, 1.0E-6F, "ctrord Q(1,0)");
        ASSERT_EQ_FLT(__real__ q[2], 1.0F, 1.0E-6F, "ctrord Q(0,1)");
        ASSERT_EQ_FLT(__real__ q[3], 0.0F, 1.0E-6F, "ctrord Q(1,1)");
    }
}

int main(void) {
    srand(42);
    test_ctrord_basic();
    print_test_summary("ctrord_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
