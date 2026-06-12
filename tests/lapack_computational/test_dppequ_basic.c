#include "../test_common.h"
#include <blas_reference.h>

static void test_dppequ_basic(void) {
    TEST_SUITE("dppequ_ basic");

    TEST_CASE("Zero size quick-return");
    {
        char uplo = 'U';
        int n = 0;
        int info = -1;
        double ap[1] = {0.0};
        double s[1] = {-1.0};
        double scond = -1.0;
        double amax = -1.0;

        dppequ_(&uplo, &n, ap, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "dppequ n=0 info");
        ASSERT_EQ_DBL(scond, 1.0, 1.0E-12, "dppequ n=0 scond");
        ASSERT_EQ_DBL(amax, 0.0, 1.0E-12, "dppequ n=0 amax");
    }

    TEST_CASE("Invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int info = 0;
        double ap[1] = {4.0};
        double s[1] = {0.0};
        double scond = 0.0;
        double amax = 0.0;

        dppequ_(&uplo, &n, ap, s, &scond, &amax, &info);

        ASSERT_EQ_INT(-1, info, "dppequ invalid uplo info");
    }

    TEST_CASE("Negative order reports argument error");
    {
        char uplo = 'U';
        int n = -2;
        int info = 0;
        double ap[1] = {0.0};
        double s[1] = {0.0};
        double scond = 0.0;
        double amax = 0.0;

        dppequ_(&uplo, &n, ap, s, &scond, &amax, &info);

        ASSERT_EQ_INT(-2, info, "dppequ negative n info");
    }

    TEST_CASE("Nonpositive lower packed diagonal reports first bad index");
    {
        char uplo = 'L';
        int n = 2;
        int info = 0;
        double ap[3] = {9.0, 1.0, 0.0};
        double s[2] = {0.0, 0.0};
        double scond = 0.0;
        double amax = -1.0;

        dppequ_(&uplo, &n, ap, s, &scond, &amax, &info);

        ASSERT_EQ_INT(2, info, "dppequ zero diagonal info");
        ASSERT_EQ_DBL(amax, 9.0, 1.0E-12, "dppequ zero diagonal amax");
    }

    TEST_CASE("Upper packed diagonal scaling uses min and max diagonal entries");
    {
        char uplo = 'U';
        int n = 2;
        int info = -1;
        double ap[3] = {9.0, 1.0, 25.0};
        double s[2] = {0.0, 0.0};
        double scond = 0.0;
        double amax = 0.0;

        dppequ_(&uplo, &n, ap, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "dppequ scaling info");
        ASSERT_EQ_DBL(s[0], 1.0 / 3.0, 1.0E-12, "dppequ s[0]");
        ASSERT_EQ_DBL(s[1], 0.2, 1.0E-12, "dppequ s[1]");
        ASSERT_EQ_DBL(scond, 0.6, 1.0E-12, "dppequ scond");
        ASSERT_EQ_DBL(amax, 25.0, 1.0E-12, "dppequ amax");
    }
}

int main(void) {
    srand(42);
    test_dppequ_basic();
    print_test_summary("dppequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
