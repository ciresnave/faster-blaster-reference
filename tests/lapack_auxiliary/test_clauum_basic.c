#include "../test_common.h"

extern void clauum_(char *uplo, int *n, float _Complex *a, int *lda, int *info);

static float _Complex make_clauum_complex(float real_part, float imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static void assert_clauum_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

static void test_clauum_basic(void) {
    TEST_SUITE("clauum_ basic");

    TEST_CASE("Upper-triangular 2x2 product matches U * U^H");
    {
        char uplo = 'U';
        int n = 2;
        int lda = 2;
        int info = -1;
        float _Complex a[4] = {make_clauum_complex(1.0F, 0.0F), make_clauum_complex(0.0F, 0.0F),
                               make_clauum_complex(2.0F, 1.0F), make_clauum_complex(3.0F, 0.0F)};

        clauum_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "clauum upper info");
        assert_clauum_eq(a[0], make_clauum_complex(6.0F, 0.0F), "clauum upper a11");
        assert_clauum_eq(a[1], make_clauum_complex(0.0F, 0.0F), "clauum upper a21");
        assert_clauum_eq(a[2], make_clauum_complex(6.0F, 3.0F), "clauum upper a12");
        assert_clauum_eq(a[3], make_clauum_complex(9.0F, 0.0F), "clauum upper a22");
    }

    TEST_CASE("Lower-triangular 2x2 product matches L^H * L");
    {
        char uplo = 'L';
        int n = 2;
        int lda = 2;
        int info = -1;
        float _Complex a[4] = {make_clauum_complex(1.0F, 0.0F), make_clauum_complex(2.0F, -1.0F),
                               make_clauum_complex(0.0F, 0.0F), make_clauum_complex(3.0F, 0.0F)};

        clauum_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "clauum lower info");
        assert_clauum_eq(a[0], make_clauum_complex(6.0F, 0.0F), "clauum lower a11");
        assert_clauum_eq(a[1], make_clauum_complex(6.0F, -3.0F), "clauum lower a21");
        assert_clauum_eq(a[2], make_clauum_complex(0.0F, 0.0F), "clauum lower a12");
        assert_clauum_eq(a[3], make_clauum_complex(9.0F, 0.0F), "clauum lower a22");
    }

    TEST_CASE("Invalid uplo reports info = -1");
    {
        char uplo = 'N';
        int n = 1;
        int lda = 1;
        int info = 0;
        float _Complex a[1] = {make_clauum_complex(7.0F, -2.0F)};

        clauum_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, -1, "clauum invalid uplo info");
        assert_clauum_eq(a[0], make_clauum_complex(7.0F, -2.0F), "clauum invalid uplo preserves a");
    }

    TEST_CASE("n = 0 quick return leaves data unchanged");
    {
        char uplo = 'U';
        int n = 0;
        int lda = 1;
        int info = -1;
        float _Complex a[1] = {make_clauum_complex(9.0F, 9.0F)};

        clauum_(&uplo, &n, a, &lda, &info);

        ASSERT_EQ_INT(info, 0, "clauum quick return info");
        assert_clauum_eq(a[0], make_clauum_complex(9.0F, 9.0F), "clauum quick return preserves a");
    }
}

int main(void) {
    srand(42);
    test_clauum_basic();
    print_test_summary("clauum_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
