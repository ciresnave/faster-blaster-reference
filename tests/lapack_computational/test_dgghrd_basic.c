/* Deterministic tests for dgghrd_. */
#include "../test_common.h"
#include <math.h>

extern void dgghrd_(char *compq, char *compz, int *n, int *ilo, int *ihi, double *a, int *lda, double *b, int *ldb,
                    double *q, int *ldq, double *z, int *ldz, int *info);

static void test_dgghrd_basic(void) {
    TEST_SUITE("dgghrd_ basic");

    TEST_CASE("Rejects negative n");
    {
        char compq = 'N';
        char compz = 'N';
        int n = -1, ilo = 1, ihi = 1, lda = 1, ldb = 1, ldq = 1, ldz = 1, info = 0;
        double a[1] = {0.0};
        double b[1] = {0.0};
        double q[1] = {0.0};
        double z[1] = {0.0};
        dgghrd_(&compq, &compz, &n, &ilo, &ihi, a, &lda, b, &ldb, q, &ldq, z, &ldz, &info);
        ASSERT_EQ_INT(-3, info, "dgghrd_ rejects negative n");
    }

    TEST_CASE("Initializes Q and Z for 1x1 input");
    {
        char compq = 'I';
        char compz = 'I';
        int n = 1, ilo = 1, ihi = 1, lda = 1, ldb = 1, ldq = 1, ldz = 1, info = -1;
        double a[1] = {2.0};
        double b[1] = {3.0};
        double q[1] = {0.0};
        double z[1] = {0.0};
        dgghrd_(&compq, &compz, &n, &ilo, &ihi, a, &lda, b, &ldb, q, &ldq, z, &ldz, &info);
        ASSERT_EQ_INT(0, info, "dgghrd_ succeeds on 1x1 input");
        ASSERT_EQ_DBL(1.0, q[0], 1.0e-12, "dgghrd_ initializes Q to identity");
        ASSERT_EQ_DBL(1.0, z[0], 1.0e-12, "dgghrd_ initializes Z to identity");
        ASSERT_EQ_DBL(2.0, a[0], 1.0e-12, "dgghrd_ preserves A(1,1)");
        ASSERT_EQ_DBL(3.0, b[0], 1.0e-12, "dgghrd_ preserves B(1,1)");
    }

    TEST_CASE("Reduces a 3x3 pair to Hessenberg-triangular form");
    {
        char compq = 'N';
        char compz = 'N';
        int n = 3, ilo = 1, ihi = 3, lda = 3, ldb = 3, info = -1;
        double a[9] = {1.0, 4.0, 7.0, 2.0, 5.0, 8.0, 3.0, 6.0, 9.0};
        double b[9] = {5.0, 0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 0.0, 3.0};
        dgghrd_(&compq, &compz, &n, &ilo, &ihi, a, &lda, b, &ldb, NULL, NULL, NULL, NULL, &info);
        ASSERT_EQ_INT(0, info, "dgghrd_ reduces a simple pair");
        ASSERT_EQ_DBL(0.0, fabs(a[2]), 1.0e-10, "dgghrd_ zeros A(3,1)");
        ASSERT_EQ_DBL(0.0, fabs(b[1]), 1.0e-10, "dgghrd_ zeros B(2,1)");
        ASSERT_EQ_DBL(0.0, fabs(b[2]), 1.0e-10, "dgghrd_ zeros B(3,1)");
        ASSERT_EQ_DBL(0.0, fabs(b[5]), 1.0e-10, "dgghrd_ zeros B(3,2)");
    }
}

int main(void) {
    srand(42);
    test_dgghrd_basic();
    print_test_summary("dgghrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
