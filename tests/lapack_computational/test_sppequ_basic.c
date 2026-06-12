#include "../test_common.h"
#include <blas_reference.h>

static void test_sppequ_basic(void) {
    TEST_SUITE("sppequ_ basic");

    TEST_CASE("Zero size quick-return");
    {
        char uplo = 'U';
        int n = 0;
        int info = -1;
        float ap[1] = {0.0F};
        float s[1] = {-1.0F};
        float scond = -1.0F;
        float amax = -1.0F;

        sppequ_(&uplo, &n, ap, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "sppequ n=0 info");
        ASSERT_EQ_FLT(scond, 1.0F, 1.0E-7F, "sppequ n=0 scond");
        ASSERT_EQ_FLT(amax, 0.0F, 1.0E-7F, "sppequ n=0 amax");
    }

    TEST_CASE("Invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int info = 0;
        float ap[1] = {4.0F};
        float s[1] = {0.0F};
        float scond = 0.0F;
        float amax = 0.0F;

        sppequ_(&uplo, &n, ap, s, &scond, &amax, &info);

        ASSERT_EQ_INT(-1, info, "sppequ invalid uplo info");
    }

    TEST_CASE("Negative order reports argument error");
    {
        char uplo = 'U';
        int n = -2;
        int info = 0;
        float ap[1] = {0.0F};
        float s[1] = {0.0F};
        float scond = 0.0F;
        float amax = 0.0F;

        sppequ_(&uplo, &n, ap, s, &scond, &amax, &info);

        ASSERT_EQ_INT(-2, info, "sppequ negative n info");
    }

    TEST_CASE("Nonpositive lower packed diagonal reports first bad index");
    {
        char uplo = 'L';
        int n = 2;
        int info = 0;
        float ap[3] = {4.0F, 1.0F, 0.0F};
        float s[2] = {0.0F, 0.0F};
        float scond = 0.0F;
        float amax = -1.0F;

        sppequ_(&uplo, &n, ap, s, &scond, &amax, &info);

        ASSERT_EQ_INT(2, info, "sppequ zero diagonal info");
        ASSERT_EQ_FLT(amax, 4.0F, 1.0E-7F, "sppequ zero diagonal amax");
    }

    TEST_CASE("Upper packed diagonal scaling uses min and max diagonal entries");
    {
        char uplo = 'U';
        int n = 2;
        int info = -1;
        float ap[3] = {4.0F, 1.0F, 16.0F};
        float s[2] = {0.0F, 0.0F};
        float scond = 0.0F;
        float amax = 0.0F;

        sppequ_(&uplo, &n, ap, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "sppequ scaling info");
        ASSERT_EQ_FLT(s[0], 0.5F, 1.0E-7F, "sppequ s[0]");
        ASSERT_EQ_FLT(s[1], 0.25F, 1.0E-7F, "sppequ s[1]");
        ASSERT_EQ_FLT(scond, 0.5F, 1.0E-7F, "sppequ scond");
        ASSERT_EQ_FLT(amax, 16.0F, 1.0E-7F, "sppequ amax");
    }
}

int main(void) {
    srand(42);
    test_sppequ_basic();
    print_test_summary("sppequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
