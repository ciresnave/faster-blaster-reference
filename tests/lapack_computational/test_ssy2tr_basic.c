/* Deterministic tests for ssy2tr_. */
#include "../test_common.h"
#include <blas_reference.h>

static void test_ssy2tr_basic(void) {
    TEST_SUITE("ssy2tr_ basic");

    TEST_CASE("Rejects invalid triangle selector");
    {
        char uplo = 'N';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int info = 0;
        float a[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float b[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        ssy2tr_(&uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, -1, "ssy2tr_ rejects invalid triangle selector");
    }

    TEST_CASE("Copies upper triangle into triangular storage");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int info = -1;
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float b[4] = {-1.0F, -1.0F, -1.0F, -1.0F};

        ssy2tr_(&uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "ssy2tr_ accepts upper-triangle copy");
        ASSERT_EQ_FLT(b[0], 1.0F, 1.0E-6F, "ssy2tr_ copies upper (0,0)");
        ASSERT_EQ_FLT(b[2], 3.0F, 1.0E-6F, "ssy2tr_ copies upper (0,1)");
        ASSERT_EQ_FLT(b[3], 4.0F, 1.0E-6F, "ssy2tr_ copies upper (1,1)");
        ASSERT_EQ_FLT(b[1], -1.0F, 1.0E-6F, "ssy2tr_ leaves lower entry untouched for upper copy");
    }

    TEST_CASE("Copies lower triangle into triangular storage");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int ldb = 2;
        int info = -1;
        float a[4] = {1.0F, 2.0F, 3.0F, 4.0F};
        float b[4] = {-1.0F, -1.0F, -1.0F, -1.0F};

        ssy2tr_(&uplo, &n, a, &lda, b, &ldb, &info);
        ASSERT_EQ_INT(info, 0, "ssy2tr_ accepts lower-triangle copy");
        ASSERT_EQ_FLT(b[0], 1.0F, 1.0E-6F, "ssy2tr_ copies lower (0,0)");
        ASSERT_EQ_FLT(b[1], 2.0F, 1.0E-6F, "ssy2tr_ copies lower (1,0)");
        ASSERT_EQ_FLT(b[3], 4.0F, 1.0E-6F, "ssy2tr_ copies lower (1,1)");
        ASSERT_EQ_FLT(b[2], -1.0F, 1.0E-6F, "ssy2tr_ leaves upper entry untouched for lower copy");
    }
}

int main(void) {
    test_ssy2tr_basic();
    print_test_summary("ssy2tr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
