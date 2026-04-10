/* Focused tests for clacgv_ */
#include "../test_common.h"

extern void clacgv_(int *n, float _Complex *x, int *incx);

static float _Complex make_complexf(float real_part, float imag_part) {
    float _Complex value = 0.0F;
    __real__(value) = real_part;
    __imag__(value) = imag_part;
    return value;
}

static void test_clacgv_basic(void) {
    TEST_SUITE("clacgv_ basic");

    TEST_CASE("Unit stride conjugates every element");
    {
        int n = 3;
        int incx = 1;
        float _Complex x[3] = {
            make_complexf(1.0F, 2.0F),
            make_complexf(-3.0F, 4.5F),
            make_complexf(5.0F, -6.0F)
        };

        clacgv_(&n, x, &incx);

        ASSERT_EQ_FLT(__real__(x[0]), 1.0f, 1e-6f, "clacgv unit stride x[0] real");
        ASSERT_EQ_FLT(__imag__(x[0]), -2.0f, 1e-6f, "clacgv unit stride x[0] imag");
        ASSERT_EQ_FLT(__real__(x[1]), -3.0f, 1e-6f, "clacgv unit stride x[1] real");
        ASSERT_EQ_FLT(__imag__(x[1]), -4.5f, 1e-6f, "clacgv unit stride x[1] imag");
        ASSERT_EQ_FLT(__real__(x[2]), 5.0f, 1e-6f, "clacgv unit stride x[2] real");
        ASSERT_EQ_FLT(__imag__(x[2]), 6.0f, 1e-6f, "clacgv unit stride x[2] imag");
    }

    TEST_CASE("Positive stride conjugates only logical elements");
    {
        int n = 3;
        int incx = 2;
        float _Complex x[5] = {
            make_complexf(1.0F, 2.0F),
            make_complexf(9.0F, 8.0F),
            make_complexf(-3.0F, -4.0F),
            make_complexf(7.0F, -6.0F),
            make_complexf(5.5F, 0.5F)
        };

        clacgv_(&n, x, &incx);

        ASSERT_EQ_FLT(__imag__(x[0]), -2.0f, 1e-6f, "clacgv stride-2 touches first logical element");
        ASSERT_EQ_FLT(__imag__(x[2]), 4.0f, 1e-6f, "clacgv stride-2 touches middle logical element");
        ASSERT_EQ_FLT(__imag__(x[4]), -0.5f, 1e-6f, "clacgv stride-2 touches last logical element");
        ASSERT_EQ_FLT(__imag__(x[1]), 8.0f, 1e-6f, "clacgv stride-2 preserves first gap");
        ASSERT_EQ_FLT(__imag__(x[3]), -6.0f, 1e-6f, "clacgv stride-2 preserves second gap");
    }

    TEST_CASE("Negative stride uses LAPACK starting offset");
    {
        int n = 3;
        int incx = -2;
        float _Complex x[5] = {
            make_complexf(1.0F, 1.0F),
            make_complexf(8.0F, 7.0F),
            make_complexf(2.0F, -3.0F),
            make_complexf(6.0F, -5.0F),
            make_complexf(-4.0F, 9.0F)
        };

        clacgv_(&n, x, &incx);

        ASSERT_EQ_FLT(__imag__(x[4]), -9.0f, 1e-6f, "clacgv negative stride touches logical first element");
        ASSERT_EQ_FLT(__imag__(x[2]), 3.0f, 1e-6f, "clacgv negative stride touches logical second element");
        ASSERT_EQ_FLT(__imag__(x[0]), -1.0f, 1e-6f, "clacgv negative stride touches logical third element");
        ASSERT_EQ_FLT(__imag__(x[1]), 7.0f, 1e-6f, "clacgv negative stride preserves untouched gap");
        ASSERT_EQ_FLT(__imag__(x[3]), -5.0f, 1e-6f, "clacgv negative stride preserves other gap");
    }

    TEST_CASE("Zero stride toggles the same element repeatedly");
    {
        int n_odd = 3;
        int n_even = 4;
        int incx = 0;
        float _Complex odd_x[2] = {make_complexf(2.0F, 5.0F), make_complexf(-1.0F, 7.0F)};
        float _Complex even_x[2] = {make_complexf(2.0F, 5.0F), make_complexf(-1.0F, 7.0F)};

        clacgv_(&n_odd, odd_x, &incx);
        clacgv_(&n_even, even_x, &incx);

        ASSERT_EQ_FLT(__real__(odd_x[0]), 2.0f, 1e-6f, "clacgv zero stride odd keeps real part");
        ASSERT_EQ_FLT(__imag__(odd_x[0]), -5.0f, 1e-6f, "clacgv zero stride odd conjugates once overall");
        ASSERT_EQ_FLT(__real__(even_x[0]), 2.0f, 1e-6f, "clacgv zero stride even keeps real part");
        ASSERT_EQ_FLT(__imag__(even_x[0]), 5.0f, 1e-6f, "clacgv zero stride even returns to original");
        ASSERT_EQ_FLT(__imag__(odd_x[1]), 7.0f, 1e-6f, "clacgv zero stride preserves untargeted element");
        ASSERT_EQ_FLT(__imag__(even_x[1]), 7.0f, 1e-6f, "clacgv zero stride leaves second array element untouched");
    }

    TEST_CASE("n equals zero is a quick return");
    {
        int n = 0;
        int incx = -3;
        float _Complex x[2] = {make_complexf(4.0F, 6.0F), make_complexf(-2.0F, -8.0F)};

        clacgv_(&n, x, &incx);

        ASSERT_EQ_FLT(__imag__(x[0]), 6.0f, 1e-6f, "clacgv n=0 leaves first element untouched");
        ASSERT_EQ_FLT(__imag__(x[1]), -8.0f, 1e-6f, "clacgv n=0 leaves second element untouched");
    }
}

int main(void) {
    srand(42);
    test_clacgv_basic();
    print_test_summary("clacgv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
