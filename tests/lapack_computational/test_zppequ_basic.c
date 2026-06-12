#include "../test_common.h"
#include <blas_reference.h>

static void test_zppequ_basic(void) {
    TEST_SUITE("zppequ_ basic");

    TEST_CASE("Zero size quick-return");
    {
        char uplo = 'U';
        int n = 0;
        int info = -1;
        double _Complex ap[1] = {0.0};
        double s[1] = {-1.0};
        double scond = -1.0;
        double amax = -1.0;

        zppequ_(&uplo, &n, ap, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "zppequ n=0 info");
        ASSERT_EQ_DBL(scond, 1.0, 1.0E-12, "zppequ n=0 scond");
        ASSERT_EQ_DBL(amax, 0.0, 1.0E-12, "zppequ n=0 amax");
    }

    TEST_CASE("Invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int info = 0;
        double _Complex ap[1] = {4.0};
        double s[1] = {0.0};
        double scond = 0.0;
        double amax = 0.0;

        zppequ_(&uplo, &n, ap, s, &scond, &amax, &info);

        ASSERT_EQ_INT(-1, info, "zppequ invalid uplo info");
    }

    TEST_CASE("Negative order reports argument error");
    {
        char uplo = 'U';
        int n = -2;
        int info = 0;
        double _Complex ap[1] = {0.0};
        double s[1] = {0.0};
        double scond = 0.0;
        double amax = 0.0;

        zppequ_(&uplo, &n, ap, s, &scond, &amax, &info);

        ASSERT_EQ_INT(-2, info, "zppequ negative n info");
    }

    TEST_CASE("Nonpositive lower packed diagonal reports first bad index");
    {
        char uplo = 'L';
        int n = 2;
        int info = 0;
        double _Complex ap[3] = {9.0, 1.0, 0.0};
        double s[2] = {0.0, 0.0};
        double scond = 0.0;
        double amax = -1.0;

        zppequ_(&uplo, &n, ap, s, &scond, &amax, &info);

        ASSERT_EQ_INT(2, info, "zppequ zero diagonal info");
        ASSERT_EQ_DBL(amax, 9.0, 1.0E-12, "zppequ zero diagonal amax");
    }

    TEST_CASE("Upper packed diagonal scaling uses min and max diagonal entries");
    {
        char uplo = 'U';
        int n = 2;
        int info = -1;
        double _Complex ap[3] = {9.0, 1.0, 25.0};
        double s[2] = {0.0, 0.0};
        double scond = 0.0;
        double amax = 0.0;

        zppequ_(&uplo, &n, ap, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "zppequ scaling info");
        ASSERT_EQ_DBL(s[0], 1.0 / 3.0, 1.0E-12, "zppequ s[0]");
        ASSERT_EQ_DBL(s[1], 0.2, 1.0E-12, "zppequ s[1]");
        ASSERT_EQ_DBL(scond, 0.6, 1.0E-12, "zppequ scond");
        ASSERT_EQ_DBL(amax, 25.0, 1.0E-12, "zppequ amax");
    }
}

int main(void) {
    srand(42);
    test_zppequ_basic();
    print_test_summary("zppequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
