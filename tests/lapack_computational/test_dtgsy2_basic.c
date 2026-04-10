/* Deterministic tests for dtgsy2_. */
#include "../test_common.h"

extern void dtgsy2_(char *trans, int *ijob, int *m, int *n, const double *a, int *lda, const double *b, int *ldb,
                    double *c, int *ldc, const double *d, int *ldd, const double *e, int *lde, double *f, int *ldf,
                    double *scale, double *rdsum, double *rdscal, int *iwork, int *pq, int *info);

static void test_dtgsy2_basic(void) {
    TEST_SUITE("dtgsy2_ basic");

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
        int pq = 0;
        int info = 0;
        int iwork[1] = {0};
        double a[1] = {1.0};
        double b[1] = {2.0};
        double c[1] = {8.0};
        double d[1] = {3.0};
        double e[1] = {4.0};
        double f[1] = {18.0};
        double scale = -1.0;
        double rdsum = -1.0;
        double rdscal = -1.0;

        dtgsy2_(&trans, &ijob, &m, &n, a, &lda, b, &ldb, c, &ldc, d, &ldd, e, &lde, f, &ldf, &scale, &rdsum, &rdscal,
                iwork, &pq, &info);
        ASSERT_EQ_INT(-3, info, "dtgsy2_ rejects negative m");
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
        int pq = -1;
        int info = -1;
        int iwork[1] = {0};
        double a[1] = {0.0};
        double b[1] = {0.0};
        double c[1] = {0.0};
        double d[1] = {0.0};
        double e[1] = {0.0};
        double f[1] = {0.0};
        double scale = -1.0;
        double rdsum = -1.0;
        double rdscal = -1.0;

        dtgsy2_(&trans, &ijob, &m, &n, a, &lda, b, &ldb, c, &ldc, d, &ldd, e, &lde, f, &ldf, &scale, &rdsum, &rdscal,
                iwork, &pq, &info);
        ASSERT_EQ_INT(0, info, "dtgsy2_ accepts empty problem");
        ASSERT_EQ_DBL(1.0, scale, 1.0e-12, "dtgsy2_ returns scale=1 for empty problem");
        ASSERT_EQ_DBL(0.0, rdsum, 1.0e-12, "dtgsy2_ returns rdsum=0 for empty problem");
        ASSERT_EQ_DBL(1.0, rdscal, 1.0e-12, "dtgsy2_ returns rdscal=1 for empty problem");
        ASSERT_EQ_INT(0, pq, "dtgsy2_ returns pq=0 for empty problem");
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
        int pq = -1;
        int info = -1;
        int iwork[1] = {0};
        double a[1] = {1.0};
        double b[1] = {2.0};
        double c[1] = {8.0};
        double d[1] = {3.0};
        double e[1] = {4.0};
        double f[1] = {18.0};
        double scale = 0.0;
        double rdsum = 0.0;
        double rdscal = 0.0;

        dtgsy2_(&trans, &ijob, &m, &n, a, &lda, b, &ldb, c, &ldc, d, &ldd, e, &lde, f, &ldf, &scale, &rdsum, &rdscal,
                iwork, &pq, &info);
        ASSERT_EQ_INT(0, info, "dtgsy2_ solves 1x1 system");
        ASSERT_EQ_DBL(1.0, scale, 1.0e-12, "dtgsy2_ returns scale=1 on success");
        ASSERT_EQ_DBL(2.0, c[0], 1.0e-12, "dtgsy2_ computes R");
        ASSERT_EQ_DBL(3.0, f[0], 1.0e-12, "dtgsy2_ computes L");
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
        int pq = -1;
        int info = -1;
        int iwork[1] = {0};
        double a[1] = {1.0};
        double b[1] = {2.0};
        double c[1] = {5.0};
        double d[1] = {2.0};
        double e[1] = {4.0};
        double f[1] = {6.0};
        double scale = 1.0;
        double rdsum = 0.0;
        double rdscal = 0.0;

        dtgsy2_(&trans, &ijob, &m, &n, a, &lda, b, &ldb, c, &ldc, d, &ldd, e, &lde, f, &ldf, &scale, &rdsum, &rdscal,
                iwork, &pq, &info);
        ASSERT_EQ_INT(1, info, "dtgsy2_ reports singular coupled system");
        ASSERT_EQ_DBL(0.5, scale, 1.0e-12, "dtgsy2_ reduces scale on singular system");
    }
}

int main(void) {
    srand(42);
    test_dtgsy2_basic();
    print_test_summary("dtgsy2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
