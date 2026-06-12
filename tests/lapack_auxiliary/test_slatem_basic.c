/* Tests for slatem_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slatem_(char *uplo, int *n, float *a, int *lda, int *iseed, float *work);

static void test_slatem_basic(void) {
    TEST_SUITE("slatem_ basic");

    TEST_CASE("Builds an identity matrix in column-major storage");
    {
        char uplo = 'U';
        int n = 3;
        int lda = 3;
        int iseed = 0;
        float a[9] = {
            9.0F, 8.0F, 7.0F, 6.0F, 5.0F, 4.0F, 3.0F, 2.0F, 1.0F,
        };
        float work[3] = {11.0F, 12.0F, 13.0F};

        slatem_(&uplo, &n, a, &lda, &iseed, work);

        ASSERT_EQ_FLT(a[0], 1.0F, 0.0F, "slatem a(1,1)");
        ASSERT_EQ_FLT(a[1], 0.0F, 0.0F, "slatem a(2,1)");
        ASSERT_EQ_FLT(a[2], 0.0F, 0.0F, "slatem a(3,1)");
        ASSERT_EQ_FLT(a[3], 0.0F, 0.0F, "slatem a(1,2)");
        ASSERT_EQ_FLT(a[4], 1.0F, 0.0F, "slatem a(2,2)");
        ASSERT_EQ_FLT(a[5], 0.0F, 0.0F, "slatem a(3,2)");
        ASSERT_EQ_FLT(a[6], 0.0F, 0.0F, "slatem a(1,3)");
        ASSERT_EQ_FLT(a[7], 0.0F, 0.0F, "slatem a(2,3)");
        ASSERT_EQ_FLT(a[8], 1.0F, 0.0F, "slatem a(3,3)");
        ASSERT_EQ_INT(iseed, 0, "slatem leaves iseed unchanged");
        ASSERT_EQ_FLT(work[0], 11.0F, 0.0F, "slatem leaves work unchanged");
    }

    TEST_CASE("Leaves data unchanged when lda is too small");
    {
        char uplo = 'L';
        int n = 3;
        int lda = 2;
        int iseed = 17;
        float a[6] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F};
        float work[2] = {7.0F, 8.0F};

        slatem_(&uplo, &n, a, &lda, &iseed, work);

        ASSERT_EQ_FLT(a[0], 1.0F, 0.0F, "slatem invalid lda keeps a0");
        ASSERT_EQ_FLT(a[3], 4.0F, 0.0F, "slatem invalid lda keeps a3");
        ASSERT_EQ_FLT(a[5], 6.0F, 0.0F, "slatem invalid lda keeps a5");
        ASSERT_EQ_INT(iseed, 17, "slatem invalid lda keeps iseed");
        ASSERT_EQ_FLT(work[1], 8.0F, 0.0F, "slatem invalid lda keeps work");
    }
}

int main(void) {
    srand(42);
    test_slatem_basic();
    print_test_summary("slatem_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
