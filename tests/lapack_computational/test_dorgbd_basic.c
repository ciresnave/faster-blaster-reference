/* Test for dorgbd_ live behavior */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static void test_dorgbd_nonpositive_sizes_quick_return(void) {
    int m = 0;
    int n = 3;
    double a[4] = {1.0, 2.0, 3.0, 4.0};
    int lda = 2;
    double work[2] = {5.0, 6.0};
    int lwork = 2;
    int info = -1;

    dorgbd_(&m, &n, a, &lda, work, &lwork, &info);

    ASSERT_EQ_INT(0, info, "dorgbd_ quick return info");
    ASSERT_EQ_DBL(a[0], 1.0, 0.0, "dorgbd_ quick return preserves a[0]");
    ASSERT_EQ_DBL(a[3], 4.0, 0.0, "dorgbd_ quick return preserves a[3]");
    ASSERT_EQ_DBL(work[0], 5.0, 0.0, "dorgbd_ quick return preserves work[0]");
}

static void test_dorgbd_workspace_query_returns_mn(void) {
    int m = 2;
    int n = 3;
    double a[6] = {0.0};
    int lda = 2;
    double work[2] = {-1.0, 7.0};
    int lwork = -1;
    int info = -1;

    dorgbd_(&m, &n, a, &lda, work, &lwork, &info);

    ASSERT_EQ_INT(0, info, "dorgbd_ query info");
    ASSERT_EQ_DBL(work[0], 6.0, 0.0, "dorgbd_ query work[0]");
    ASSERT_EQ_DBL(work[1], 7.0, 0.0, "dorgbd_ query preserves work tail");
}

static void test_dorgbd_writes_identity_with_lda_stride(void) {
    int m = 3;
    int n = 2;
    double a[8] = {
        -1.0, -2.0, -3.0, -4.0, -5.0, -6.0, -7.0, -8.0,
    };
    int lda = 4;
    double work[1] = {9.0};
    int lwork = 1;
    int info = -1;

    dorgbd_(&m, &n, a, &lda, work, &lwork, &info);

    ASSERT_EQ_INT(0, info, "dorgbd_ valid info");
    ASSERT_EQ_DBL(a[0], 1.0, 0.0, "dorgbd_ a(0,0)");
    ASSERT_EQ_DBL(a[1], 0.0, 0.0, "dorgbd_ a(1,0)");
    ASSERT_EQ_DBL(a[2], 0.0, 0.0, "dorgbd_ a(2,0)");
    ASSERT_EQ_DBL(a[4], 0.0, 0.0, "dorgbd_ a(0,1)");
    ASSERT_EQ_DBL(a[5], 1.0, 0.0, "dorgbd_ a(1,1)");
    ASSERT_EQ_DBL(a[6], 0.0, 0.0, "dorgbd_ a(2,1)");
    ASSERT_EQ_DBL(a[3], -4.0, 0.0, "dorgbd_ preserves column 0 padding");
    ASSERT_EQ_DBL(a[7], -8.0, 0.0, "dorgbd_ preserves column 1 padding");
}

static void test_dorgbd_basic(void) {
    TEST_SUITE("dorgbd_ basic");

    TEST_CASE("nonpositive sizes return immediately");
    test_dorgbd_nonpositive_sizes_quick_return();

    TEST_CASE("workspace query returns m*n");
    test_dorgbd_workspace_query_returns_mn();

    TEST_CASE("positive path writes identity");
    test_dorgbd_writes_identity_with_lda_stride();
}

int main(void) {
    srand(42);
    test_dorgbd_basic();
    print_test_summary("dorgbd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
