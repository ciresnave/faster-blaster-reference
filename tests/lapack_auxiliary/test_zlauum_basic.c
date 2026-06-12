#include "../test_common.h"

extern void zlauum_(char *uplo, int *n, double _Complex *a, int *lda, int *info);

static double _Complex make_zlauum_complex(double real_part, double imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static void assert_zlauum_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

static void test_zlauum_basic(void) {
    TEST_SUITE("zlauum_ basic");

    TEST_CASE("Upper-triangular 2x2 product matches U * U^H");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int info = -1;
        double _Complex a[4] = {make_zlauum_complex(1.0, 0.0), make_zlauum_complex(0.0, 0.0),
                                make_zlauum_complex(2.0, 1.0), make_zlauum_complex(3.0, 0.0)};

        zlauum_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "zlauum upper info");
        assert_zlauum_eq(a[0], make_zlauum_complex(6.0, 0.0), "zlauum upper a11");
        assert_zlauum_eq(a[1], make_zlauum_complex(0.0, 0.0), "zlauum upper a21");
        assert_zlauum_eq(a[2], make_zlauum_complex(6.0, 3.0), "zlauum upper a12");
        assert_zlauum_eq(a[3], make_zlauum_complex(9.0, 0.0), "zlauum upper a22");
    }

    TEST_CASE("Lower-triangular 2x2 product matches L^H * L");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int info = -1;
        double _Complex a[4] = {make_zlauum_complex(1.0, 0.0), make_zlauum_complex(2.0, -1.0),
                                make_zlauum_complex(0.0, 0.0), make_zlauum_complex(3.0, 0.0)};

        zlauum_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "zlauum lower info");
        assert_zlauum_eq(a[0], make_zlauum_complex(6.0, 0.0), "zlauum lower a11");
        assert_zlauum_eq(a[1], make_zlauum_complex(6.0, -3.0), "zlauum lower a21");
        assert_zlauum_eq(a[2], make_zlauum_complex(0.0, 0.0), "zlauum lower a12");
        assert_zlauum_eq(a[3], make_zlauum_complex(9.0, 0.0), "zlauum lower a22");
    }

    TEST_CASE("Invalid uplo reports info = -1");
    {
        char uplo = 'N';
        int n = 1;
        int lda = 1;
        int info = 0;
        double _Complex a[1] = {make_zlauum_complex(7.0, -2.0)};

        zlauum_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, -1, "zlauum invalid uplo info");
        assert_zlauum_eq(a[0], make_zlauum_complex(7.0, -2.0), "zlauum invalid uplo preserves a");
    }

    TEST_CASE("n = 0 quick return leaves data unchanged");
    {
        char uplo = 'U';
        int n = 0;
        int lda = 1;
        int info = -1;
        double _Complex a[1] = {make_zlauum_complex(9.0, 9.0)};

        zlauum_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "zlauum quick return info");
        assert_zlauum_eq(a[0], make_zlauum_complex(9.0, 9.0), "zlauum quick return preserves a");
    }
}

int main(void) {
    srand(42);
    test_zlauum_basic();
    print_test_summary("zlauum_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
