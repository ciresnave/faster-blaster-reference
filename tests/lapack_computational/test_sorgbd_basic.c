/* Test for sorgbd_ live behavior */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static void test_sorgbd_nonpositive_sizes_quick_return(void) {
    int m = 0;
    int n = 3;
    float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};
    int lda = 2;
    float work[2] = {5.0F, 6.0F};
    int lwork = 2;
    int info = -1;

    sorgbd_(&m, &n, a, &lda, work, &lwork, &info);

    ASSERT_EQ_INT(0, info, "sorgbd_ quick return info");
    ASSERT_EQ_FLT(a[0], 1.0F, 0.0F, "sorgbd_ quick return preserves a[0]");
    ASSERT_EQ_FLT(a[3], 4.0F, 0.0F, "sorgbd_ quick return preserves a[3]");
    ASSERT_EQ_FLT(work[0], 5.0F, 0.0F, "sorgbd_ quick return preserves work[0]");
}

static void test_sorgbd_workspace_query_returns_mn(void) {
    int m = 2;
    int n = 3;
    float a[6] = {0.0F};
    int lda = 2;
    float work[2] = {-1.0F, 7.0F};
    int lwork = -1;
    int info = -1;

    sorgbd_(&m, &n, a, &lda, work, &lwork, &info);

    ASSERT_EQ_INT(0, info, "sorgbd_ query info");
    ASSERT_EQ_FLT(work[0], 6.0F, 0.0F, "sorgbd_ query work[0]");
    ASSERT_EQ_FLT(work[1], 7.0F, 0.0F, "sorgbd_ query preserves work tail");
}

static void test_sorgbd_writes_identity_with_lda_stride(void) {
    int m = 3;
    int n = 2;
    float a[8] = {
        -1.0F, -2.0F, -3.0F, -4.0F, -5.0F, -6.0F, -7.0F, -8.0F,
    };
    int lda = 4;
    float work[1] = {9.0F};
    int lwork = 1;
    int info = -1;

    sorgbd_(&m, &n, a, &lda, work, &lwork, &info);

    ASSERT_EQ_INT(0, info, "sorgbd_ valid info");
    ASSERT_EQ_FLT(a[0], 1.0F, 0.0F, "sorgbd_ a(0,0)");
    ASSERT_EQ_FLT(a[1], 0.0F, 0.0F, "sorgbd_ a(1,0)");
    ASSERT_EQ_FLT(a[2], 0.0F, 0.0F, "sorgbd_ a(2,0)");
    ASSERT_EQ_FLT(a[4], 0.0F, 0.0F, "sorgbd_ a(0,1)");
    ASSERT_EQ_FLT(a[5], 1.0F, 0.0F, "sorgbd_ a(1,1)");
    ASSERT_EQ_FLT(a[6], 0.0F, 0.0F, "sorgbd_ a(2,1)");
    ASSERT_EQ_FLT(a[3], -4.0F, 0.0F, "sorgbd_ preserves column 0 padding");
    ASSERT_EQ_FLT(a[7], -8.0F, 0.0F, "sorgbd_ preserves column 1 padding");
}

static void test_sorgbd_basic(void) {
    TEST_SUITE("sorgbd_ basic");

    TEST_CASE("nonpositive sizes return immediately");
    test_sorgbd_nonpositive_sizes_quick_return();

    TEST_CASE("workspace query returns m*n");
    test_sorgbd_workspace_query_returns_mn();

    TEST_CASE("positive path writes identity");
    test_sorgbd_writes_identity_with_lda_stride();
}

int main(void) {
    srand(42);
    test_sorgbd_basic();
    print_test_summary("sorgbd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
