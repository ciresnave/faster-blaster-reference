/* Deterministic tests for ztgsyl_. */
#include "../test_common.h"

extern void ztgsyl_(char *trans, int *ijob, int *m, int *n, const double _Complex *a, int *lda,
                    const double _Complex *b, int *ldb, double _Complex *c, int *ldc, const double _Complex *d,
                    int *ldd, const double _Complex *e, int *lde, double _Complex *f, int *ldf, double *scale,
                    double *dif, double _Complex *work, int *lwork, int *iwork, int *info);

static void test_ztgsyl_basic(void) {
    TEST_SUITE("ztgsyl_ basic");

    TEST_CASE("Rejects negative m");
    {
        char trans = 'N';
        int ijob = 0;
        int m = -1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldc = 1;
        int ldd = 1;
        int lde = 1;
        int ldf = 1;
        int lwork = 1;
        int info = 0;
        int iwork[1] = {0};
        double _Complex a[1] = {1.0};
        double _Complex b[1] = {2.0};
        double _Complex c[1] = {8.0};
        double _Complex d[1] = {3.0};
        double _Complex e[1] = {4.0};
        double _Complex f[1] = {18.0};
        double _Complex work[1] = {0.0};
        double scale = -1.0;
        double dif = -1.0;

        ztgsyl_(&trans, &ijob, &m, &n, a, &lda, b, &ldb, c, &ldc, d, &ldd, e, &lde, f, &ldf, &scale, &dif, work, &lwork,
                iwork, &info);
        ASSERT_EQ_INT(-3, info, "ztgsyl_ rejects negative m");
    }

    TEST_CASE("Returns defaults for empty problem");
    {
        char trans = 'N';
        int ijob = 0;
        int m = 0;
        int n = 0;
        int lda = 1;
        int ldb = 1;
        int ldc = 1;
        int ldd = 1;
        int lde = 1;
        int ldf = 1;
        int lwork = 1;
        int info = -1;
        int iwork[1] = {0};
        double _Complex a[1] = {0.0};
        double _Complex b[1] = {0.0};
        double _Complex c[1] = {0.0};
        double _Complex d[1] = {0.0};
        double _Complex e[1] = {0.0};
        double _Complex f[1] = {0.0};
        double _Complex work[1] = {0.0};
        double scale = -1.0;
        double dif = -1.0;

        ztgsyl_(&trans, &ijob, &m, &n, a, &lda, b, &ldb, c, &ldc, d, &ldd, e, &lde, f, &ldf, &scale, &dif, work, &lwork,
                iwork, &info);
        ASSERT_EQ_INT(0, info, "ztgsyl_ accepts empty problem");
        ASSERT_EQ_DBL(1.0, scale, 1.0e-12, "ztgsyl_ returns scale=1 for empty problem");
        ASSERT_EQ_DBL(0.0, dif, 1.0e-12, "ztgsyl_ returns dif=0 for empty problem");
    }

    TEST_CASE("Solves 1x1 coupled system");
    {
        char trans = 'N';
        int ijob = 0;
        int m = 1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldc = 1;
        int ldd = 1;
        int lde = 1;
        int ldf = 1;
        int lwork = 1;
        int info = -1;
        int iwork[1] = {0};
        double _Complex a[1] = {1.0};
        double _Complex b[1] = {2.0};
        double _Complex c[1] = {8.0};
        double _Complex d[1] = {3.0};
        double _Complex e[1] = {4.0};
        double _Complex f[1] = {18.0};
        double _Complex work[1] = {0.0};
        double scale = 0.0;
        double dif = 1.0;

        ztgsyl_(&trans, &ijob, &m, &n, a, &lda, b, &ldb, c, &ldc, d, &ldd, e, &lde, f, &ldf, &scale, &dif, work, &lwork,
                iwork, &info);
        ASSERT_EQ_INT(0, info, "ztgsyl_ solves 1x1 system");
        ASSERT_EQ_DBL(1.0, scale, 1.0e-12, "ztgsyl_ returns scale=1 on success");
        ASSERT_EQ_DBL(0.0, dif, 1.0e-12, "ztgsyl_ leaves dif at zero");
        ASSERT_EQ_DBL(2.0, __real__ c[0], 1.0e-12, "ztgsyl_ computes real part of R");
        ASSERT_EQ_DBL(0.0, __imag__ c[0], 1.0e-12, "ztgsyl_ keeps imaginary part of R at zero");
        ASSERT_EQ_DBL(3.0, __real__ f[0], 1.0e-12, "ztgsyl_ computes real part of L");
        ASSERT_EQ_DBL(0.0, __imag__ f[0], 1.0e-12, "ztgsyl_ keeps imaginary part of L at zero");
    }

    TEST_CASE("Reports singular 1x1 system");
    {
        char trans = 'N';
        int ijob = 0;
        int m = 1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int ldc = 1;
        int ldd = 1;
        int lde = 1;
        int ldf = 1;
        int lwork = 1;
        int info = -1;
        int iwork[1] = {0};
        double _Complex a[1] = {1.0};
        double _Complex b[1] = {2.0};
        double _Complex c[1] = {5.0};
        double _Complex d[1] = {2.0};
        double _Complex e[1] = {4.0};
        double _Complex f[1] = {6.0};
        double _Complex work[1] = {0.0};
        double scale = 1.0;
        double dif = 0.0;

        ztgsyl_(&trans, &ijob, &m, &n, a, &lda, b, &ldb, c, &ldc, d, &ldd, e, &lde, f, &ldf, &scale, &dif, work, &lwork,
                iwork, &info);
        ASSERT_EQ_INT(1, info, "ztgsyl_ reports singular coupled system");
        ASSERT_EQ_DBL(0.5, scale, 1.0e-12, "ztgsyl_ reduces scale on singular system");
        ASSERT_EQ_DBL(0.0, dif, 1.0e-12, "ztgsyl_ keeps dif at zero on singular system");
    }
}

int main(void) {
    srand(42);
    test_ztgsyl_basic();
    print_test_summary("ztgsyl_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
