#include "../test_common.h"

#ifndef JIT_CREATE_COMPLEX_FN
#error "JIT_CREATE_COMPLEX_FN must be defined"
#endif

#ifndef JIT_CREATE_COMPLEX_GET_PTR_FN
#error "JIT_CREATE_COMPLEX_GET_PTR_FN must be defined"
#endif

#ifndef JIT_CREATE_COMPLEX_DESTROY_FN
#error "JIT_CREATE_COMPLEX_DESTROY_FN must be defined"
#endif

#ifndef JIT_CREATE_COMPLEX_LABEL
#error "JIT_CREATE_COMPLEX_LABEL must be defined"
#endif

#ifndef JIT_CREATE_COMPLEX_TYPE
#error "JIT_CREATE_COMPLEX_TYPE must be defined"
#endif

#ifndef JIT_CREATE_COMPLEX_KERNEL_TYPE
#error "JIT_CREATE_COMPLEX_KERNEL_TYPE must be defined"
#endif

#ifndef JIT_CREATE_COMPLEX_MAKE
#error "JIT_CREATE_COMPLEX_MAKE must be defined"
#endif

#ifndef JIT_CREATE_COMPLEX_REAL_PART
#error "JIT_CREATE_COMPLEX_REAL_PART must be defined"
#endif

#ifndef JIT_CREATE_COMPLEX_IMAG_PART
#error "JIT_CREATE_COMPLEX_IMAG_PART must be defined"
#endif

#ifndef JIT_CREATE_COMPLEX_ASSERT_PART
#error "JIT_CREATE_COMPLEX_ASSERT_PART must be defined"
#endif

#ifndef JIT_CREATE_COMPLEX_IEEE_COMPARE
#error "JIT_CREATE_COMPLEX_IEEE_COMPARE must be defined"
#endif

static void assert_jit_create_complex_equal(JIT_CREATE_COMPLEX_TYPE actual, JIT_CREATE_COMPLEX_TYPE expected,
                                            const char *real_label, const char *imag_label) {
    JIT_CREATE_COMPLEX_ASSERT_PART(JIT_CREATE_COMPLEX_REAL_PART(actual), JIT_CREATE_COMPLEX_REAL_PART(expected),
                                   real_label);
    JIT_CREATE_COMPLEX_ASSERT_PART(JIT_CREATE_COMPLEX_IMAG_PART(actual), JIT_CREATE_COMPLEX_IMAG_PART(expected),
                                   imag_label);
}

static void test_jit_create_complex_rejects_null_jitter(void) {
    TEST_CASE(JIT_CREATE_COMPLEX_LABEL " rejects null jitter");

    int status = JIT_CREATE_COMPLEX_FN(NULL, 'N', 'N', 2, 2, 2, JIT_CREATE_COMPLEX_MAKE(1, 0), 2, 2,
                                       JIT_CREATE_COMPLEX_MAKE(0, 0), 2);

    ASSERT_EQ_INT(status, -1, JIT_CREATE_COMPLEX_LABEL " null jitter status");
}

static void test_jit_create_complex_rejects_nonpositive_shape(void) {
    TEST_CASE(JIT_CREATE_COMPLEX_LABEL " rejects nonpositive shape");

    void *handle = (void *)0x1;
    int status = JIT_CREATE_COMPLEX_FN(&handle, 'N', 'N', 2, 0, 2, JIT_CREATE_COMPLEX_MAKE(1, 0), 2, 2,
                                       JIT_CREATE_COMPLEX_MAKE(0, 0), 2);

    ASSERT_EQ_INT(status, -1, JIT_CREATE_COMPLEX_LABEL " zero cols status");
    ASSERT_TRUE(handle == (void *)0x1, JIT_CREATE_COMPLEX_LABEL " zero cols keeps handle untouched");
}

static void test_jit_create_complex_rejects_invalid_leading_dimension(void) {
    TEST_CASE(JIT_CREATE_COMPLEX_LABEL " rejects invalid leading dimension");

    void *handle = (void *)0x1;
    int status = JIT_CREATE_COMPLEX_FN(&handle, 'N', 'N', 2, 2, 2, JIT_CREATE_COMPLEX_MAKE(1, 0), 2, 2,
                                       JIT_CREATE_COMPLEX_MAKE(0, 0), 0);

    ASSERT_EQ_INT(status, -1, JIT_CREATE_COMPLEX_LABEL " invalid ldc status");
    ASSERT_TRUE(handle == (void *)0x1, JIT_CREATE_COMPLEX_LABEL " invalid ldc keeps handle untouched");
}

static void test_jit_create_complex_conjugate_numeric_result(void) {
    TEST_CASE(JIT_CREATE_COMPLEX_LABEL " conjugate numeric result");

    void *handle = NULL;
    int status = JIT_CREATE_COMPLEX_FN(&handle, 'C', 'N', 2, 2, 2, JIT_CREATE_COMPLEX_MAKE(1, 0), 2, 2,
                                       JIT_CREATE_COMPLEX_MAKE(0, 0), 2);
    ASSERT_EQ_INT(status, 0, JIT_CREATE_COMPLEX_LABEL " valid create status");
    ASSERT_TRUE(handle != NULL, JIT_CREATE_COMPLEX_LABEL " valid create handle");

    JIT_CREATE_COMPLEX_KERNEL_TYPE kernel = (JIT_CREATE_COMPLEX_KERNEL_TYPE)JIT_CREATE_COMPLEX_GET_PTR_FN(handle);
    ASSERT_TRUE(kernel != NULL, JIT_CREATE_COMPLEX_LABEL " valid create kernel");

    JIT_CREATE_COMPLEX_TYPE a[4] = {
        JIT_CREATE_COMPLEX_MAKE(1, 2),
        JIT_CREATE_COMPLEX_MAKE(3, 4),
        JIT_CREATE_COMPLEX_MAKE(5, -1),
        JIT_CREATE_COMPLEX_MAKE(6, 1),
    };
    JIT_CREATE_COMPLEX_TYPE identity[4] = {
        JIT_CREATE_COMPLEX_MAKE(1, 0),
        JIT_CREATE_COMPLEX_MAKE(0, 0),
        JIT_CREATE_COMPLEX_MAKE(0, 0),
        JIT_CREATE_COMPLEX_MAKE(1, 0),
    };
    JIT_CREATE_COMPLEX_TYPE c[4] = {
        JIT_CREATE_COMPLEX_MAKE(0, 0),
        JIT_CREATE_COMPLEX_MAKE(0, 0),
        JIT_CREATE_COMPLEX_MAKE(0, 0),
        JIT_CREATE_COMPLEX_MAKE(0, 0),
    };
    JIT_CREATE_COMPLEX_TYPE expected[4] = {
        JIT_CREATE_COMPLEX_MAKE(1, -2),
        JIT_CREATE_COMPLEX_MAKE(5, 1),
        JIT_CREATE_COMPLEX_MAKE(3, -4),
        JIT_CREATE_COMPLEX_MAKE(6, -1),
    };
    kernel(handle, a, identity, c);

    assert_jit_create_complex_equal(c[0], expected[0], JIT_CREATE_COMPLEX_LABEL " c0 real",
                                    JIT_CREATE_COMPLEX_LABEL " c0 imag");
    assert_jit_create_complex_equal(c[1], expected[1], JIT_CREATE_COMPLEX_LABEL " c1 real",
                                    JIT_CREATE_COMPLEX_LABEL " c1 imag");
    assert_jit_create_complex_equal(c[2], expected[2], JIT_CREATE_COMPLEX_LABEL " c2 real",
                                    JIT_CREATE_COMPLEX_LABEL " c2 imag");
    assert_jit_create_complex_equal(c[3], expected[3], JIT_CREATE_COMPLEX_LABEL " c3 real",
                                    JIT_CREATE_COMPLEX_LABEL " c3 imag");
    JIT_CREATE_COMPLEX_DESTROY_FN(handle);
}

static void test_jit_create_complex_kernel_ignores_null_jitter(void) {
    TEST_CASE(JIT_CREATE_COMPLEX_LABEL " kernel ignores null jitter");

    void *handle = NULL;
    int status = JIT_CREATE_COMPLEX_FN(&handle, 'N', 'N', 2, 2, 2, JIT_CREATE_COMPLEX_MAKE(1, 0), 2, 2,
                                       JIT_CREATE_COMPLEX_MAKE(0, 0), 2);
    ASSERT_EQ_INT(status, 0, JIT_CREATE_COMPLEX_LABEL " null jitter guard create status");
    ASSERT_TRUE(handle != NULL, JIT_CREATE_COMPLEX_LABEL " null jitter guard create handle");

    JIT_CREATE_COMPLEX_KERNEL_TYPE kernel = (JIT_CREATE_COMPLEX_KERNEL_TYPE)JIT_CREATE_COMPLEX_GET_PTR_FN(handle);
    ASSERT_TRUE(kernel != NULL, JIT_CREATE_COMPLEX_LABEL " null jitter guard kernel");

    JIT_CREATE_COMPLEX_TYPE a[4] = {
        JIT_CREATE_COMPLEX_MAKE(1, 0),
        JIT_CREATE_COMPLEX_MAKE(2, 0),
        JIT_CREATE_COMPLEX_MAKE(3, 0),
        JIT_CREATE_COMPLEX_MAKE(4, 0),
    };
    JIT_CREATE_COMPLEX_TYPE b[4] = {
        JIT_CREATE_COMPLEX_MAKE(5, 0),
        JIT_CREATE_COMPLEX_MAKE(6, 0),
        JIT_CREATE_COMPLEX_MAKE(7, 0),
        JIT_CREATE_COMPLEX_MAKE(8, 0),
    };
    JIT_CREATE_COMPLEX_TYPE c[4] = {
        JIT_CREATE_COMPLEX_MAKE(NAN, -0.0),
        JIT_CREATE_COMPLEX_MAKE(INFINITY, -INFINITY),
        JIT_CREATE_COMPLEX_MAKE(-INFINITY, NAN),
        JIT_CREATE_COMPLEX_MAKE(0.0, -0.0),
    };
    JIT_CREATE_COMPLEX_TYPE expected[4] = {
        JIT_CREATE_COMPLEX_MAKE(NAN, -0.0),
        JIT_CREATE_COMPLEX_MAKE(INFINITY, -INFINITY),
        JIT_CREATE_COMPLEX_MAKE(-INFINITY, NAN),
        JIT_CREATE_COMPLEX_MAKE(0.0, -0.0),
    };
    kernel(NULL, a, b, c);

    JIT_CREATE_COMPLEX_IEEE_COMPARE(c, expected, 4, JIT_CREATE_COMPLEX_LABEL " null jitter leaves output untouched");
    JIT_CREATE_COMPLEX_DESTROY_FN(handle);
}

int main(void) {
    TEST_SUITE(JIT_CREATE_COMPLEX_LABEL "_basic");
    test_jit_create_complex_rejects_null_jitter();
    test_jit_create_complex_rejects_nonpositive_shape();
    test_jit_create_complex_rejects_invalid_leading_dimension();
    test_jit_create_complex_conjugate_numeric_result();
    test_jit_create_complex_kernel_ignores_null_jitter();
    print_test_summary(JIT_CREATE_COMPLEX_LABEL "_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
