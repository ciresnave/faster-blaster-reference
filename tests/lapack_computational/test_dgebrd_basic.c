#include "../test_common.h"
#include <blas_reference.h>

static void test_dgebrd_basic(void) {
    TEST_SUITE("dgebrd_ basic");

    TEST_CASE("Rejects negative m");
    {
        int m = -1;
        int n = 1;
        double a[1] = {0.0};
        int lda = 1;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double tauq[1] = {0.0};
        double taup[1] = {0.0};
        double work[1] = {0.0};
        int lwork = 1;
        int info = 0;

        dgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "dgebrd negative m info");
    }

    TEST_CASE("Rejects negative n");
    {
        int m = 1;
        int n = -1;
        double a[1] = {0.0};
        int lda = 1;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double tauq[1] = {0.0};
        double taup[1] = {0.0};
        double work[1] = {0.0};
        int lwork = 1;
        int info = 0;

        dgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "dgebrd negative n info");
    }

    TEST_CASE("Rejects invalid lda");
    {
        int m = 2;
        int n = 1;
        double a[2] = {1.0, 2.0};
        int lda = 1;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double tauq[1] = {0.0};
        double taup[1] = {0.0};
        double work[1] = {0.0};
        int lwork = 1;
        int info = 0;

        dgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, -4, "dgebrd invalid lda info");
    }

    TEST_CASE("Rejects invalid lwork");
    {
        int m = 1;
        int n = 1;
        double a[1] = {1.0};
        int lda = 1;
        double d[1] = {0.0};
        double e[1] = {0.0};
        double tauq[1] = {0.0};
        double taup[1] = {0.0};
        double work[1] = {0.0};
        int lwork = 0;
        int info = 0;

        dgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, -10, "dgebrd invalid lwork info");
    }

    TEST_CASE("Workspace query reports positive size");
    {
        int m = 3;
        int n = 2;
        double a[6] = {0.0};
        int lda = 3;
        double d[2] = {0.0, 0.0};
        double e[2] = {0.0, 0.0};
        double tauq[2] = {0.0, 0.0};
        double taup[2] = {0.0, 0.0};
        double work[1] = {-1.0};
        int lwork = -1;
        int info = -1;

        dgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dgebrd workspace query info");
        ASSERT_EQ_DBL(work[0], 192.0, 0.0, "dgebrd workspace query size");
    }

    TEST_CASE("m=0 quick-return preserves guards");
    {
        int m = 0;
        int n = 2;
        double A[1] = {NAN};
        int lda = 1;
        double d[1] = {-0.0};
        double e[1] = {INFINITY};
        double tauq[1] = {11.0};
        double taup[1] = {-22.0};
        double work[1] = {33.0};
        int lwork = 1;
        int info = -123;
        const double expected_A[1] = {NAN};
        const double expected_d[1] = {-0.0};
        const double expected_e[1] = {INFINITY};
        const double expected_tauq[1] = {11.0};
        const double expected_taup[1] = {-22.0};
        const double expected_work[1] = {33.0};
        dgebrd_(&m, &n, A, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "dgebrd_ info for m=0");
        ASSERT_TRUE(compare_double_array_ieee(A, expected_A, 1, 0.0), "dgebrd_ preserves A");
        ASSERT_TRUE(compare_double_array_ieee(d, expected_d, 1, 0.0), "dgebrd_ preserves d");
        ASSERT_TRUE(compare_double_array_ieee(e, expected_e, 1, 0.0), "dgebrd_ preserves e");
        ASSERT_TRUE(compare_double_array_ieee(tauq, expected_tauq, 1, 0.0), "dgebrd_ preserves tauq");
        ASSERT_TRUE(compare_double_array_ieee(taup, expected_taup, 1, 0.0), "dgebrd_ preserves taup");
        ASSERT_TRUE(compare_double_array_ieee(work, expected_work, 1, 0.0), "dgebrd_ preserves work");
    }

    TEST_CASE("1x1 copies the diagonal exactly");
    {
        int m = 1;
        int n = 1;
        double a[1] = {-3.0};
        int lda = 1;
        double d[1] = {0.0};
        double e[1] = {7.0};
        double tauq[1] = {11.0};
        double taup[1] = {-22.0};
        double work[1] = {33.0};
        int lwork = 1;
        int info = -1;

        dgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "dgebrd 1x1 info");
        ASSERT_EQ_DBL(d[0], -3.0, 0.0, "dgebrd 1x1 diagonal");
        ASSERT_EQ_DBL(a[0], -3.0, 0.0, "dgebrd 1x1 matrix preserved");
        ASSERT_EQ_DBL(tauq[0], 11.0, 0.0, "dgebrd 1x1 tauq unchanged");
        ASSERT_EQ_DBL(taup[0], -22.0, 0.0, "dgebrd 1x1 taup unchanged");
        ASSERT_EQ_DBL(e[0], 7.0, 0.0, "dgebrd 1x1 e unchanged");
    }
}

int main(void) {
    srand(42);
    test_dgebrd_basic();
    print_test_summary("dgebrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
