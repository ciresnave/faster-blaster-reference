/* Focused tests for zlacgv_ */
#include "../test_common.h"

extern void zlacgv_(int *n, double _Complex *x, int *incx);

static double _Complex make_complexd(double real_part, double imag_part) {
    double _Complex value = 0.0;
    __real__(value) = real_part;
    __imag__(value) = imag_part;
    return value;
}

static void test_zlacgv_basic(void) {
    TEST_SUITE("zlacgv_ basic");

    TEST_CASE("Unit stride conjugates every element");
    {
        int n = 3;
        int incx = 1;
        double _Complex x[3] = {
            make_complexd(1.0, 2.0),
            make_complexd(-3.0, 4.5),
            make_complexd(5.0, -6.0)
        };

        zlacgv_(&n, x, &incx);

        ASSERT_EQ_DBL(__real__(x[0]), 1.0, 1e-12, "zlacgv unit stride x[0] real");
        ASSERT_EQ_DBL(__imag__(x[0]), -2.0, 1e-12, "zlacgv unit stride x[0] imag");
        ASSERT_EQ_DBL(__real__(x[1]), -3.0, 1e-12, "zlacgv unit stride x[1] real");
        ASSERT_EQ_DBL(__imag__(x[1]), -4.5, 1e-12, "zlacgv unit stride x[1] imag");
        ASSERT_EQ_DBL(__real__(x[2]), 5.0, 1e-12, "zlacgv unit stride x[2] real");
        ASSERT_EQ_DBL(__imag__(x[2]), 6.0, 1e-12, "zlacgv unit stride x[2] imag");
    }

    TEST_CASE("Positive stride conjugates only logical elements");
    {
        int n = 3;
        int incx = 2;
        double _Complex x[5] = {
            make_complexd(1.0, 2.0),
            make_complexd(9.0, 8.0),
            make_complexd(-3.0, -4.0),
            make_complexd(7.0, -6.0),
            make_complexd(5.5, 0.5)
        };

        zlacgv_(&n, x, &incx);

        ASSERT_EQ_DBL(__imag__(x[0]), -2.0, 1e-12, "zlacgv stride-2 touches first logical element");
        ASSERT_EQ_DBL(__imag__(x[2]), 4.0, 1e-12, "zlacgv stride-2 touches middle logical element");
        ASSERT_EQ_DBL(__imag__(x[4]), -0.5, 1e-12, "zlacgv stride-2 touches last logical element");
        ASSERT_EQ_DBL(__imag__(x[1]), 8.0, 1e-12, "zlacgv stride-2 preserves first gap");
        ASSERT_EQ_DBL(__imag__(x[3]), -6.0, 1e-12, "zlacgv stride-2 preserves second gap");
    }

    TEST_CASE("Negative stride uses LAPACK starting offset");
    {
        int n = 3;
        int incx = -2;
        double _Complex x[5] = {
            make_complexd(1.0, 1.0),
            make_complexd(8.0, 7.0),
            make_complexd(2.0, -3.0),
            make_complexd(6.0, -5.0),
            make_complexd(-4.0, 9.0)
        };

        zlacgv_(&n, x, &incx);

        ASSERT_EQ_DBL(__imag__(x[4]), -9.0, 1e-12, "zlacgv negative stride touches logical first element");
        ASSERT_EQ_DBL(__imag__(x[2]), 3.0, 1e-12, "zlacgv negative stride touches logical second element");
        ASSERT_EQ_DBL(__imag__(x[0]), -1.0, 1e-12, "zlacgv negative stride touches logical third element");
        ASSERT_EQ_DBL(__imag__(x[1]), 7.0, 1e-12, "zlacgv negative stride preserves untouched gap");
        ASSERT_EQ_DBL(__imag__(x[3]), -5.0, 1e-12, "zlacgv negative stride preserves other gap");
    }

    TEST_CASE("Zero stride toggles the same element repeatedly");
    {
        int n_odd = 3;
        int n_even = 4;
        int incx = 0;
        double _Complex odd_x[2] = {make_complexd(2.0, 5.0), make_complexd(-1.0, 7.0)};
        double _Complex even_x[2] = {make_complexd(2.0, 5.0), make_complexd(-1.0, 7.0)};

        zlacgv_(&n_odd, odd_x, &incx);
        zlacgv_(&n_even, even_x, &incx);

        ASSERT_EQ_DBL(__real__(odd_x[0]), 2.0, 1e-12, "zlacgv zero stride odd keeps real part");
        ASSERT_EQ_DBL(__imag__(odd_x[0]), -5.0, 1e-12, "zlacgv zero stride odd conjugates once overall");
        ASSERT_EQ_DBL(__real__(even_x[0]), 2.0, 1e-12, "zlacgv zero stride even keeps real part");
        ASSERT_EQ_DBL(__imag__(even_x[0]), 5.0, 1e-12, "zlacgv zero stride even returns to original");
        ASSERT_EQ_DBL(__imag__(odd_x[1]), 7.0, 1e-12, "zlacgv zero stride preserves untargeted element");
        ASSERT_EQ_DBL(__imag__(even_x[1]), 7.0, 1e-12, "zlacgv zero stride leaves second array element untouched");
    }

    TEST_CASE("n equals zero is a quick return");
    {
        int n = 0;
        int incx = -3;
        double _Complex x[2] = {make_complexd(4.0, 6.0), make_complexd(-2.0, -8.0)};

        zlacgv_(&n, x, &incx);

        ASSERT_EQ_DBL(__imag__(x[0]), 6.0, 1e-12, "zlacgv n=0 leaves first element untouched");
        ASSERT_EQ_DBL(__imag__(x[1]), -8.0, 1e-12, "zlacgv n=0 leaves second element untouched");
    }
}

int main(void) {
    srand(42);
    test_zlacgv_basic();
    print_test_summary("zlacgv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
