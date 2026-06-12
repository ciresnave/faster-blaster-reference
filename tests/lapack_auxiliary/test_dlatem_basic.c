/* Tests for dlatem_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlatem_(char *uplo, int *n, double *a, int *lda, int *iseed, double *work);

static void test_dlatem_basic(void) {
    TEST_SUITE("dlatem_ basic");

    TEST_CASE("Builds an identity matrix in column-major storage");
    {
        char uplo = 'U';
        int n = 3;
        int lda = 3;
        int iseed = 0;
        double a[9] = {
            9.0, 8.0, 7.0, 6.0, 5.0, 4.0, 3.0, 2.0, 1.0,
        };
        double work[3] = {11.0, 12.0, 13.0};

        dlatem_(&uplo, &n, a, &lda, &iseed, work);

        ASSERT_EQ_DBL(a[0], 1.0, 0.0, "dlatem a(1,1)");
        ASSERT_EQ_DBL(a[1], 0.0, 0.0, "dlatem a(2,1)");
        ASSERT_EQ_DBL(a[2], 0.0, 0.0, "dlatem a(3,1)");
        ASSERT_EQ_DBL(a[3], 0.0, 0.0, "dlatem a(1,2)");
        ASSERT_EQ_DBL(a[4], 1.0, 0.0, "dlatem a(2,2)");
        ASSERT_EQ_DBL(a[5], 0.0, 0.0, "dlatem a(3,2)");
        ASSERT_EQ_DBL(a[6], 0.0, 0.0, "dlatem a(1,3)");
        ASSERT_EQ_DBL(a[7], 0.0, 0.0, "dlatem a(2,3)");
        ASSERT_EQ_DBL(a[8], 1.0, 0.0, "dlatem a(3,3)");
        ASSERT_EQ_INT(iseed, 0, "dlatem leaves iseed unchanged");
        ASSERT_EQ_DBL(work[0], 11.0, 0.0, "dlatem leaves work unchanged");
    }

    TEST_CASE("Leaves data unchanged when lda is too small");
    {
        char uplo = 'L';
        int n = 3;
        int lda = 2;
        int iseed = 17;
        double a[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
        double work[2] = {7.0, 8.0};

        dlatem_(&uplo, &n, a, &lda, &iseed, work);

        ASSERT_EQ_DBL(a[0], 1.0, 0.0, "dlatem invalid lda keeps a0");
        ASSERT_EQ_DBL(a[3], 4.0, 0.0, "dlatem invalid lda keeps a3");
        ASSERT_EQ_DBL(a[5], 6.0, 0.0, "dlatem invalid lda keeps a5");
        ASSERT_EQ_INT(iseed, 17, "dlatem invalid lda keeps iseed");
        ASSERT_EQ_DBL(work[1], 8.0, 0.0, "dlatem invalid lda keeps work");
    }
}

int main(void) {
    srand(42);
    test_dlatem_basic();
    print_test_summary("dlatem_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
