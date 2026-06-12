/* Deterministic tests for ztrord_. */
#include "../test_common.h"

extern void ztrord_(const char *compq, int (*select)(const double _Complex *), const int *n, double _Complex *t,
                    const int *ldt, double _Complex *q, const int *ldq, double _Complex *w, int *m, double *s,
                    double *sep, double _Complex *work, const int *lwork, int *info);

static int select_positive_real_z(const double _Complex *value) {
    return (__real__ * value) > 0.0;
}

static double _Complex make_zc(double real_part, double imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static void test_ztrord_basic(void) {
    TEST_SUITE("ztrord_ basic");

    TEST_CASE("Rejects invalid compq");
    {
        char compq = 'X';
        int n = 0;
        int ldt = 1;
        int ldq = 1;
        int m = -1;
        int lwork = 1;
        int info = 0;
        double s = 0.0;
        double sep = 0.0;
        double _Complex t[1] = {0.0};
        double _Complex q[1] = {0.0};
        double _Complex w[1] = {0.0};
        double _Complex work[1] = {0.0};

        ztrord_(&compq, select_positive_real_z, &n, t, &ldt, q, &ldq, w, &m, &s, &sep, work, &lwork, &info);

        ASSERT_EQ_INT(info, -1, "ztrord invalid compq info");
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
        double s = 0.0;
        double sep = 0.0;
        double _Complex t[1] = {0.0};
        double _Complex q[1] = {0.0};
        double _Complex w[1] = {0.0};
        double _Complex work[1] = {0.0};

        ztrord_(&compq, select_positive_real_z, &n, t, &ldt, q, &ldq, w, &m, &s, &sep, work, &lwork, &info);

        ASSERT_EQ_INT(info, -4, "ztrord negative n info");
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
        double s = 0.0;
        double sep = 0.0;
        double _Complex t[9] = {make_zc(-1.0, 0.0), 0.0, 0.0, 0.0, make_zc(2.0, 0.0), 0.0, 0.0, 0.0, make_zc(3.0, 0.0)};
        double _Complex q[1] = {0.0};
        double _Complex w[3] = {0.0, 0.0, 0.0};
        double _Complex work[3] = {0.0, 0.0, 0.0};

        ztrord_(&compq, select_positive_real_z, &n, t, &ldt, q, &ldq, w, &m, &s, &sep, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "ztrord reorder info");
        ASSERT_EQ_INT(m, 2, "ztrord selected count");
        ASSERT_EQ_DBL(__real__ w[0], 2.0, 1.0E-12, "ztrord first reordered eigenvalue");
        ASSERT_EQ_DBL(__real__ w[1], 3.0, 1.0E-12, "ztrord second reordered eigenvalue");
        ASSERT_EQ_DBL(__real__ w[2], -1.0, 1.0E-12, "ztrord trailing unselected eigenvalue");
        ASSERT_EQ_DBL(__real__ t[0], 2.0, 1.0E-12, "ztrord reordered T(0,0)");
        ASSERT_EQ_DBL(__real__ t[4], 3.0, 1.0E-12, "ztrord reordered T(1,1)");
        ASSERT_EQ_DBL(__real__ t[8], -1.0, 1.0E-12, "ztrord reordered T(2,2)");
        ASSERT_EQ_DBL(s, 1.0, 1.0E-12, "ztrord condition estimate s");
        ASSERT_EQ_DBL(sep, 1.0, 1.0E-12, "ztrord condition estimate sep");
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
        double s = 0.0;
        double sep = 0.0;
        double _Complex t[4] = {make_zc(-2.0, 0.0), 0.0, 0.0, make_zc(3.0, 0.0)};
        double _Complex q[4] = {1.0, 0.0, 0.0, 1.0};
        double _Complex w[2] = {0.0, 0.0};
        double _Complex work[2] = {0.0, 0.0};

        ztrord_(&compq, select_positive_real_z, &n, t, &ldt, q, &ldq, w, &m, &s, &sep, work, &lwork, &info);

        ASSERT_EQ_INT(info, 0, "ztrord Q update info");
        ASSERT_EQ_DBL(__real__ q[0], 0.0, 1.0E-12, "ztrord Q(0,0)");
        ASSERT_EQ_DBL(__real__ q[1], 1.0, 1.0E-12, "ztrord Q(1,0)");
        ASSERT_EQ_DBL(__real__ q[2], 1.0, 1.0E-12, "ztrord Q(0,1)");
        ASSERT_EQ_DBL(__real__ q[3], 0.0, 1.0E-12, "ztrord Q(1,1)");
    }
}

int main(void) {
    srand(42);
    test_ztrord_basic();
    print_test_summary("ztrord_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
