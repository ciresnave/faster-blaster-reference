/* Deterministic tests for dggrqf_. */
#include "../test_common.h"

#include <math.h>

extern void dggrqf_(int *m, int *p, int *n, double *a, int *lda, double *taua, double *b, int *ldb, double *taub,
                    double *work, int *lwork, int *info);

static void test_dggrqf_basic(void) {
    TEST_SUITE("dggrqf_ basic");

    TEST_CASE("Rejects negative m");
    {
        int m = -1;
        int p = 1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 1;
        int info = 0;
        double a[1] = {0.0};
        double taua[1] = {0.0};
        double b[1] = {0.0};
        double taub[1] = {0.0};
        double work[1] = {0.0};

        dggrqf_(&m, &p, &n, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "dggrqf_ rejects negative m");
    }

    TEST_CASE("Rejects ldb smaller than p");
    {
        int m = 1;
        int p = 2;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 4;
        int info = 0;
        double a[1] = {0.0};
        double taua[1] = {0.0};
        double b[2] = {0.0, 0.0};
        double taub[1] = {0.0};
        double work[4] = {0.0, 0.0, 0.0, 0.0};

        dggrqf_(&m, &p, &n, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, -8, "dggrqf_ rejects ldb < p");
    }

    TEST_CASE("Workspace query returns positive size");
    {
        int m = 1;
        int p = 1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = -1;
        int info = -1;
        double a[1] = {0.0};
        double taua[1] = {0.0};
        double b[1] = {0.0};
        double taub[1] = {0.0};
        double work[1] = {0.0};

        dggrqf_(&m, &p, &n, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dggrqf_ workspace query succeeds");
        ASSERT_TRUE(work[0] >= 1.0, "dggrqf_ workspace query returns positive size");
    }

    TEST_CASE("Scalar coupled factorization preserves magnitudes");
    {
        int m = 1;
        int p = 1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 8;
        int info = -1;
        double a[1] = {2.0};
        double taua[1] = {0.0};
        double b[1] = {3.0};
        double taub[1] = {0.0};
        double work[8] = {0.0};

        dggrqf_(&m, &p, &n, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dggrqf_ factors 1x1 pair");
        ASSERT_EQ_DBL(fabs(a[0]), 2.0, 1.0e-12, "dggrqf_ preserves |A(1,1)|");
        ASSERT_EQ_DBL(fabs(b[0]), 3.0, 1.0e-12, "dggrqf_ preserves |B(1,1)|");
    }
}

int main(void) {
    srand(42);
    test_dggrqf_basic();
    print_test_summary("dggrqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
