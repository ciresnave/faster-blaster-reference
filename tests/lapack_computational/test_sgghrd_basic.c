/* Deterministic tests for sgghrd_. */
#include "../test_common.h"
#include <math.h>

extern void sgghrd_(char *compq, char *compz, int *n, int *ilo, int *ihi, float *a, int *lda, float *b, int *ldb,
                    float *q, int *ldq, float *z, int *ldz, int *info);

static void test_sgghrd_basic(void) {
    TEST_SUITE("sgghrd_ basic");

    TEST_CASE("Rejects negative n");
    {
        char compq = 'N';
        char compz = 'N';
        int n = -1, ilo = 1, ihi = 1, lda = 1, ldb = 1, ldq = 1, ldz = 1, info = 0;
        float a[1] = {0.0F};
        float b[1] = {0.0F};
        float q[1] = {0.0F};
        float z[1] = {0.0F};
        sgghrd_(&compq, &compz, &n, &ilo, &ihi, a, &lda, b, &ldb, q, &ldq, z, &ldz, &info);
        ASSERT_EQ_INT(-3, info, "sgghrd_ rejects negative n");
    }

    TEST_CASE("Initializes Q and Z for 1x1 input");
    {
        char compq = 'I';
        char compz = 'I';
        int n = 1, ilo = 1, ihi = 1, lda = 1, ldb = 1, ldq = 1, ldz = 1, info = -1;
        float a[1] = {2.0F};
        float b[1] = {3.0F};
        float q[1] = {0.0F};
        float z[1] = {0.0F};
        sgghrd_(&compq, &compz, &n, &ilo, &ihi, a, &lda, b, &ldb, q, &ldq, z, &ldz, &info);
        ASSERT_EQ_INT(0, info, "sgghrd_ succeeds on 1x1 input");
        ASSERT_EQ_FLT(1.0F, q[0], 1.0e-6F, "sgghrd_ initializes Q to identity");
        ASSERT_EQ_FLT(1.0F, z[0], 1.0e-6F, "sgghrd_ initializes Z to identity");
        ASSERT_EQ_FLT(2.0F, a[0], 1.0e-6F, "sgghrd_ preserves A(1,1)");
        ASSERT_EQ_FLT(3.0F, b[0], 1.0e-6F, "sgghrd_ preserves B(1,1)");
    }

    TEST_CASE("Reduces a 3x3 pair to Hessenberg-triangular form");
    {
        char compq = 'N';
        char compz = 'N';
        int n = 3, ilo = 1, ihi = 3, lda = 3, ldb = 3, info = -1;
        float a[9] = {1.0F, 4.0F, 7.0F, 2.0F, 5.0F, 8.0F, 3.0F, 6.0F, 9.0F};
        float b[9] = {5.0F, 0.0F, 0.0F, 0.0F, 4.0F, 0.0F, 0.0F, 0.0F, 3.0F};
        sgghrd_(&compq, &compz, &n, &ilo, &ihi, a, &lda, b, &ldb, NULL, NULL, NULL, NULL, &info);
        ASSERT_EQ_INT(0, info, "sgghrd_ reduces a simple pair");
        ASSERT_EQ_FLT(0.0F, fabsf(a[2]), 1.0e-5F, "sgghrd_ zeros A(3,1)");
        ASSERT_EQ_FLT(0.0F, fabsf(b[1]), 1.0e-5F, "sgghrd_ zeros B(2,1)");
        ASSERT_EQ_FLT(0.0F, fabsf(b[2]), 1.0e-5F, "sgghrd_ zeros B(3,1)");
        ASSERT_EQ_FLT(0.0F, fabsf(b[5]), 1.0e-5F, "sgghrd_ zeros B(3,2)");
    }
}

int main(void) {
    srand(42);
    test_sgghrd_basic();
    print_test_summary("sgghrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
