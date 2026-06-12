#include "../test_common.h"
#include <blas_reference.h>

static void test_sgebrd_basic(void) {
    TEST_SUITE("sgebrd_ basic");

    TEST_CASE("Rejects negative m");
    {
        int m = -1;
        int n = 1;
        float a[1] = {0.0F};
        int lda = 1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float tauq[1] = {0.0F};
        float taup[1] = {0.0F};
        float work[1] = {0.0F};
        int lwork = 1;
        int info = 0;

        sgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, -1, "sgebrd negative m info");
    }

    TEST_CASE("Rejects negative n");
    {
        int m = 1;
        int n = -1;
        float a[1] = {0.0F};
        int lda = 1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float tauq[1] = {0.0F};
        float taup[1] = {0.0F};
        float work[1] = {0.0F};
        int lwork = 1;
        int info = 0;

        sgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "sgebrd negative n info");
    }

    TEST_CASE("Rejects invalid lda");
    {
        int m = 2;
        int n = 1;
        float a[2] = {1.0F, 2.0F};
        int lda = 1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float tauq[1] = {0.0F};
        float taup[1] = {0.0F};
        float work[1] = {0.0F};
        int lwork = 1;
        int info = 0;

        sgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, -4, "sgebrd invalid lda info");
    }

    TEST_CASE("Rejects invalid lwork");
    {
        int m = 1;
        int n = 1;
        float a[1] = {1.0F};
        int lda = 1;
        float d[1] = {0.0F};
        float e[1] = {0.0F};
        float tauq[1] = {0.0F};
        float taup[1] = {0.0F};
        float work[1] = {0.0F};
        int lwork = 0;
        int info = 0;

        sgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, -10, "sgebrd invalid lwork info");
    }

    TEST_CASE("Workspace query reports positive size");
    {
        int m = 3;
        int n = 2;
        float a[6] = {0.0F};
        int lda = 3;
        float d[2] = {0.0F, 0.0F};
        float e[2] = {0.0F, 0.0F};
        float tauq[2] = {0.0F, 0.0F};
        float taup[2] = {0.0F, 0.0F};
        float work[1] = {-1.0F};
        int lwork = -1;
        int info = -1;

        sgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sgebrd workspace query info");
        ASSERT_EQ_FLT(work[0], 192.0F, 0.0F, "sgebrd workspace query size");
    }

    TEST_CASE("m=0 quick-return preserves guards");
    {
        int m = 0;
        int n = 2;
        float A[1] = {NAN};
        int lda = 1;
        float d[1] = {-0.0F};
        float e[1] = {INFINITY};
        float tauq[1] = {11.0F};
        float taup[1] = {-22.0F};
        float work[1] = {33.0F};
        int lwork = 1;
        int info = -123;
        const float expected_A[1] = {NAN};
        const float expected_d[1] = {-0.0F};
        const float expected_e[1] = {INFINITY};
        const float expected_tauq[1] = {11.0F};
        const float expected_taup[1] = {-22.0F};
        const float expected_work[1] = {33.0F};
        sgebrd_(&m, &n, A, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_TRUE(info == 0, "sgebrd_ info for m=0");
        ASSERT_TRUE(compare_float_array_ieee(A, expected_A, 1, 0.0F), "sgebrd_ preserves A");
        ASSERT_TRUE(compare_float_array_ieee(d, expected_d, 1, 0.0F), "sgebrd_ preserves d");
        ASSERT_TRUE(compare_float_array_ieee(e, expected_e, 1, 0.0F), "sgebrd_ preserves e");
        ASSERT_TRUE(compare_float_array_ieee(tauq, expected_tauq, 1, 0.0F), "sgebrd_ preserves tauq");
        ASSERT_TRUE(compare_float_array_ieee(taup, expected_taup, 1, 0.0F), "sgebrd_ preserves taup");
        ASSERT_TRUE(compare_float_array_ieee(work, expected_work, 1, 0.0F), "sgebrd_ preserves work");
    }

    TEST_CASE("1x1 copies the diagonal exactly");
    {
        int m = 1;
        int n = 1;
        float a[1] = {-3.0F};
        int lda = 1;
        float d[1] = {0.0F};
        float e[1] = {7.0F};
        float tauq[1] = {11.0F};
        float taup[1] = {-22.0F};
        float work[1] = {33.0F};
        int lwork = 1;
        int info = -1;

        sgebrd_(&m, &n, a, &lda, d, e, tauq, taup, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "sgebrd 1x1 info");
        ASSERT_EQ_FLT(d[0], -3.0F, 0.0F, "sgebrd 1x1 diagonal");
        ASSERT_EQ_FLT(a[0], -3.0F, 0.0F, "sgebrd 1x1 matrix preserved");
        ASSERT_EQ_FLT(tauq[0], 11.0F, 0.0F, "sgebrd 1x1 tauq unchanged");
        ASSERT_EQ_FLT(taup[0], -22.0F, 0.0F, "sgebrd 1x1 taup unchanged");
        ASSERT_EQ_FLT(e[0], 7.0F, 0.0F, "sgebrd 1x1 e unchanged");
    }
}

int main(void) {
    srand(42);
    test_sgebrd_basic();
    print_test_summary("sgebrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
