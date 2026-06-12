/* Tests for dlates_ */
#include "../test_common.h"
#include <stdlib.h>

extern void dlates_(char *uplo, int *n, double *a, int *lda);

static void test_dlates_basic(void) {
    TEST_SUITE("dlates_ basic");

    TEST_CASE("Zero-fills the active matrix entries");
    {
        char uplo = 'U';
        int n = 3;
        int lda = 3;
        double a[9] = {
            1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0,
        };

        dlates_(&uplo, &n, a, &lda);

        for (int i = 0; i < 9; ++i) {
            ASSERT_EQ_DBL(a[i], 0.0, 0.0, "dlates zero-fills matrix");
        }
    }

    TEST_CASE("Leaves data unchanged when lda is too small");
    {
        char uplo = 'L';
        int n = 3;
        int lda = 2;
        double a[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};

        dlates_(&uplo, &n, a, &lda);

        ASSERT_EQ_DBL(a[0], 1.0, 0.0, "dlates invalid lda keeps a0");
        ASSERT_EQ_DBL(a[3], 4.0, 0.0, "dlates invalid lda keeps a3");
        ASSERT_EQ_DBL(a[5], 6.0, 0.0, "dlates invalid lda keeps a5");
    }
}

int main(void) {
    srand(42);
    test_dlates_basic();
    print_test_summary("dlates_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
