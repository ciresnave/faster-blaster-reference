/* Deterministic tests for cgghrd_. */
#include "../test_common.h"
#include <math.h>

extern void cgghrd_(char *compq, char *compz, int *n, int *ilo, int *ihi, float _Complex *a, int *lda,
                    float _Complex *b, int *ldb, float _Complex *q, int *ldq, float _Complex *z, int *ldz, int *info);

static void test_cgghrd_basic(void) {
    TEST_SUITE("cgghrd_ basic");

    TEST_CASE("Rejects negative n");
    {
        char compq = 'N';
        char compz = 'N';
        int n = -1, ilo = 1, ihi = 1, lda = 1, ldb = 1, ldq = 1, ldz = 1, info = 0;
        float _Complex a[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex q[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex z[1] = {0.0F + (0.0F * _Complex_I)};
        cgghrd_(&compq, &compz, &n, &ilo, &ihi, a, &lda, b, &ldb, q, &ldq, z, &ldz, &info);
        ASSERT_EQ_INT(-3, info, "cgghrd_ rejects negative n");
    }

    TEST_CASE("Initializes Q and Z for 1x1 input");
    {
        char compq = 'I';
        char compz = 'I';
        int n = 1, ilo = 1, ihi = 1, lda = 1, ldb = 1, ldq = 1, ldz = 1, info = -1;
        float _Complex a[1] = {2.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {3.0F + (0.0F * _Complex_I)};
        float _Complex q[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex z[1] = {0.0F + (0.0F * _Complex_I)};
        cgghrd_(&compq, &compz, &n, &ilo, &ihi, a, &lda, b, &ldb, q, &ldq, z, &ldz, &info);
        ASSERT_EQ_INT(0, info, "cgghrd_ succeeds on 1x1 input");
        ASSERT_EQ_FLT(1.0F, crealf(q[0]), 1.0e-6F, "cgghrd_ initializes Q real part");
        ASSERT_EQ_FLT(0.0F, cimagf(q[0]), 1.0e-6F, "cgghrd_ initializes Q imag part");
        ASSERT_EQ_FLT(1.0F, crealf(z[0]), 1.0e-6F, "cgghrd_ initializes Z real part");
        ASSERT_EQ_FLT(0.0F, cimagf(z[0]), 1.0e-6F, "cgghrd_ initializes Z imag part");
        ASSERT_EQ_FLT(2.0F, cabsf(a[0]), 1.0e-6F, "cgghrd_ preserves |A(1,1)|");
        ASSERT_EQ_FLT(3.0F, cabsf(b[0]), 1.0e-6F, "cgghrd_ preserves |B(1,1)|");
    }

    TEST_CASE("Reduces a 3x3 pair to Hessenberg-triangular form");
    {
        char compq = 'N';
        char compz = 'N';
        int n = 3, ilo = 1, ihi = 3, lda = 3, ldb = 3, info = -1;
        float _Complex a[9] = {1.0F + (0.0F * _Complex_I), 4.0F + (1.0F * _Complex_I), 7.0F + (2.0F * _Complex_I),
                               2.0F - (1.0F * _Complex_I), 5.0F + (0.0F * _Complex_I), 8.0F + (1.0F * _Complex_I),
                               3.0F + (0.0F * _Complex_I), 6.0F - (1.0F * _Complex_I), 9.0F + (0.0F * _Complex_I)};
        float _Complex b[9] = {5.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (0.0F * _Complex_I), 4.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 3.0F + (0.0F * _Complex_I)};
        cgghrd_(&compq, &compz, &n, &ilo, &ihi, a, &lda, b, &ldb, NULL, NULL, NULL, NULL, &info);
        ASSERT_EQ_INT(0, info, "cgghrd_ reduces a simple pair");
        ASSERT_EQ_FLT(0.0F, cabsf(a[2]), 1.0e-4F, "cgghrd_ zeros A(3,1)");
        ASSERT_EQ_FLT(0.0F, cabsf(b[1]), 1.0e-4F, "cgghrd_ zeros B(2,1)");
        ASSERT_EQ_FLT(0.0F, cabsf(b[2]), 1.0e-4F, "cgghrd_ zeros B(3,1)");
        ASSERT_EQ_FLT(0.0F, cabsf(b[5]), 1.0e-4F, "cgghrd_ zeros B(3,2)");
    }
}

int main(void) {
    srand(42);
    test_cgghrd_basic();
    print_test_summary("cgghrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
