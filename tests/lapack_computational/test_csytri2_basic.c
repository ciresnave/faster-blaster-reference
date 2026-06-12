#include "../test_common.h"
#include <blas_reference.h>

static void test_csytri2_basic(void) {
    TEST_SUITE("csytri2_ basic");

    TEST_CASE("Workspace query reports the minimum workspace");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = -1;
        int info = -1;
        int ipiv[2] = {1, 2};
        float _Complex a[4] = {4.0F, 1.0F, 1.0F, 3.0F};
        float _Complex work[1] = {0.0F};

        csytri2_(&uplo, &n, a, &lda, ipiv, work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "csytri2 query info");
        ASSERT_EQ_FLT((float)__real__ work[0], 2.0F, 1.0E-6F, "csytri2 query workspace");
    }

    TEST_CASE("2x2 symmetric factorization is inverted exactly");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int lwork = 2;
        int info = -1;
        int ipiv[2] = {0, 0};
        float _Complex a[4] = {4.0F, 1.0F, 1.0F, 3.0F};
        float _Complex fact_work[2] = {0.0F, 0.0F};
        float _Complex inv_work[2] = {0.0F, 0.0F};

        csytrf_(&uplo, &n, a, &lda, ipiv, fact_work, &lwork, &info);
        ASSERT_EQ_INT(0, info, "csytrf factorization for csytri2_");

        info = -1;
        csytri2_(&uplo, &n, a, &lda, ipiv, inv_work, &lwork, &info);

        ASSERT_EQ_INT(0, info, "csytri2 info");
        ASSERT_EQ_FLT((float)__real__ a[0], 3.0F / 11.0F, 1.0E-6F, "csytri2 inverse (0,0)");
        ASSERT_EQ_FLT((float)__real__ a[1], -1.0F / 11.0F, 1.0E-6F, "csytri2 inverse (1,0)");
        ASSERT_EQ_FLT((float)__real__ a[2], -1.0F / 11.0F, 1.0E-6F, "csytri2 inverse (0,1)");
        ASSERT_EQ_FLT((float)__real__ a[3], 4.0F / 11.0F, 1.0E-6F, "csytri2 inverse (1,1)");
    }
}

int main(void) {
    srand(42);
    test_csytri2_basic();
    print_test_summary("csytri2_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
