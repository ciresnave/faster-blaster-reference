#include "../test_common.h"

#ifndef JIT_GET_PTR_COMPLEX_CREATE_FN
#error "JIT_GET_PTR_COMPLEX_CREATE_FN must be defined"
#endif

#ifndef JIT_GET_PTR_COMPLEX_FN
#error "JIT_GET_PTR_COMPLEX_FN must be defined"
#endif

#ifndef JIT_GET_PTR_COMPLEX_DESTROY_FN
#error "JIT_GET_PTR_COMPLEX_DESTROY_FN must be defined"
#endif

#ifndef JIT_GET_PTR_COMPLEX_LABEL
#error "JIT_GET_PTR_COMPLEX_LABEL must be defined"
#endif

#ifndef JIT_GET_PTR_COMPLEX_TYPE
#error "JIT_GET_PTR_COMPLEX_TYPE must be defined"
#endif

#ifndef JIT_GET_PTR_COMPLEX_KERNEL_TYPE
#error "JIT_GET_PTR_COMPLEX_KERNEL_TYPE must be defined"
#endif

#ifndef JIT_GET_PTR_COMPLEX_MAKE
#error "JIT_GET_PTR_COMPLEX_MAKE must be defined"
#endif

#ifndef JIT_GET_PTR_COMPLEX_REAL_PART
#error "JIT_GET_PTR_COMPLEX_REAL_PART must be defined"
#endif

#ifndef JIT_GET_PTR_COMPLEX_IMAG_PART
#error "JIT_GET_PTR_COMPLEX_IMAG_PART must be defined"
#endif

#ifndef JIT_GET_PTR_COMPLEX_ASSERT_PART
#error "JIT_GET_PTR_COMPLEX_ASSERT_PART must be defined"
#endif

#define JIT_GET_PTR_COMPARE_COMPLEX_IEEE(actual, expected, count)                                                      \
    _Generic(*(actual),                                                                                                \
        float _Complex: compare_complex_float_array_ieee,                                                              \
        double _Complex: compare_complex_double_array_ieee)(                                                           \
        (actual), (expected), (count), _Generic(*(actual), float _Complex: 1.0e-5F, double _Complex: 1.0e-12))

static void test_jit_get_ptr_complex_rejects_null_handle(void) {
    TEST_CASE(JIT_GET_PTR_COMPLEX_LABEL " rejects null handle");

    ASSERT_TRUE(JIT_GET_PTR_COMPLEX_FN(NULL) == NULL, JIT_GET_PTR_COMPLEX_LABEL " null handle result");
}

static void test_jit_get_ptr_complex_returns_non_null_for_valid_handle(void) {
    TEST_CASE(JIT_GET_PTR_COMPLEX_LABEL " returns non-null for valid handle");

    void *handle = NULL;
    int status = JIT_GET_PTR_COMPLEX_CREATE_FN(&handle, 'N', 'N', 2, 2, 2, JIT_GET_PTR_COMPLEX_MAKE(1, 0), 2, 2,
                                               JIT_GET_PTR_COMPLEX_MAKE(0, 0), 2);
    ASSERT_EQ_INT(status, 0, JIT_GET_PTR_COMPLEX_LABEL " valid create status");
    ASSERT_TRUE(handle != NULL, JIT_GET_PTR_COMPLEX_LABEL " valid create handle");
    ASSERT_TRUE(JIT_GET_PTR_COMPLEX_FN(handle) != NULL, JIT_GET_PTR_COMPLEX_LABEL " valid get ptr");
    JIT_GET_PTR_COMPLEX_DESTROY_FN(handle);
}

static void test_jit_get_ptr_complex_conjugate_numeric_result(void) {
    TEST_CASE(JIT_GET_PTR_COMPLEX_LABEL " conjugate numeric result");

    void *handle = NULL;
    int status = JIT_GET_PTR_COMPLEX_CREATE_FN(&handle, 'C', 'N', 2, 2, 2, JIT_GET_PTR_COMPLEX_MAKE(1, 0), 2, 2,
                                               JIT_GET_PTR_COMPLEX_MAKE(0, 0), 2);
    ASSERT_EQ_INT(status, 0, JIT_GET_PTR_COMPLEX_LABEL " conjugate create status");
    ASSERT_TRUE(handle != NULL, JIT_GET_PTR_COMPLEX_LABEL " conjugate create handle");

    JIT_GET_PTR_COMPLEX_KERNEL_TYPE kernel = (JIT_GET_PTR_COMPLEX_KERNEL_TYPE)JIT_GET_PTR_COMPLEX_FN(handle);
    ASSERT_TRUE(kernel != NULL, JIT_GET_PTR_COMPLEX_LABEL " conjugate kernel");

    JIT_GET_PTR_COMPLEX_TYPE a[4] = {
        JIT_GET_PTR_COMPLEX_MAKE(1, 2),
        JIT_GET_PTR_COMPLEX_MAKE(3, 4),
        JIT_GET_PTR_COMPLEX_MAKE(5, -1),
        JIT_GET_PTR_COMPLEX_MAKE(6, 1),
    };
    JIT_GET_PTR_COMPLEX_TYPE identity[4] = {
        JIT_GET_PTR_COMPLEX_MAKE(1, 0),
        JIT_GET_PTR_COMPLEX_MAKE(0, 0),
        JIT_GET_PTR_COMPLEX_MAKE(0, 0),
        JIT_GET_PTR_COMPLEX_MAKE(1, 0),
    };
    JIT_GET_PTR_COMPLEX_TYPE c[4] = {
        JIT_GET_PTR_COMPLEX_MAKE(0, 0),
        JIT_GET_PTR_COMPLEX_MAKE(0, 0),
        JIT_GET_PTR_COMPLEX_MAKE(0, 0),
        JIT_GET_PTR_COMPLEX_MAKE(0, 0),
    };
    JIT_GET_PTR_COMPLEX_TYPE expected[4] = {
        JIT_GET_PTR_COMPLEX_MAKE(1, -2),
        JIT_GET_PTR_COMPLEX_MAKE(5, 1),
        JIT_GET_PTR_COMPLEX_MAKE(3, -4),
        JIT_GET_PTR_COMPLEX_MAKE(6, -1),
    };
    kernel(handle, a, identity, c);

    ASSERT_TRUE(JIT_GET_PTR_COMPARE_COMPLEX_IEEE(c, expected, 4), JIT_GET_PTR_COMPLEX_LABEL " conjugate result");
    JIT_GET_PTR_COMPLEX_DESTROY_FN(handle);
}

static void test_jit_get_ptr_complex_kernel_ignores_null_jitter(void) {
    TEST_CASE(JIT_GET_PTR_COMPLEX_LABEL " kernel ignores null jitter");

    void *handle = NULL;
    int status = JIT_GET_PTR_COMPLEX_CREATE_FN(&handle, 'N', 'N', 2, 2, 2, JIT_GET_PTR_COMPLEX_MAKE(1, 0), 2, 2,
                                               JIT_GET_PTR_COMPLEX_MAKE(0, 0), 2);
    ASSERT_EQ_INT(status, 0, JIT_GET_PTR_COMPLEX_LABEL " null jitter create status");
    ASSERT_TRUE(handle != NULL, JIT_GET_PTR_COMPLEX_LABEL " null jitter create handle");

    JIT_GET_PTR_COMPLEX_KERNEL_TYPE kernel = (JIT_GET_PTR_COMPLEX_KERNEL_TYPE)JIT_GET_PTR_COMPLEX_FN(handle);
    ASSERT_TRUE(kernel != NULL, JIT_GET_PTR_COMPLEX_LABEL " null jitter kernel");

    JIT_GET_PTR_COMPLEX_TYPE a[4] = {
        JIT_GET_PTR_COMPLEX_MAKE(1, 0),
        JIT_GET_PTR_COMPLEX_MAKE(2, 0),
        JIT_GET_PTR_COMPLEX_MAKE(3, 0),
        JIT_GET_PTR_COMPLEX_MAKE(4, 0),
    };
    JIT_GET_PTR_COMPLEX_TYPE b[4] = {
        JIT_GET_PTR_COMPLEX_MAKE(5, 0),
        JIT_GET_PTR_COMPLEX_MAKE(6, 0),
        JIT_GET_PTR_COMPLEX_MAKE(7, 0),
        JIT_GET_PTR_COMPLEX_MAKE(8, 0),
    };
    JIT_GET_PTR_COMPLEX_TYPE c[4] = {
        JIT_GET_PTR_COMPLEX_MAKE(NAN, -0.0),
        JIT_GET_PTR_COMPLEX_MAKE(INFINITY, -INFINITY),
        JIT_GET_PTR_COMPLEX_MAKE(-INFINITY, NAN),
        JIT_GET_PTR_COMPLEX_MAKE(0.0, -0.0),
    };
    JIT_GET_PTR_COMPLEX_TYPE expected[4] = {
        JIT_GET_PTR_COMPLEX_MAKE(NAN, -0.0),
        JIT_GET_PTR_COMPLEX_MAKE(INFINITY, -INFINITY),
        JIT_GET_PTR_COMPLEX_MAKE(-INFINITY, NAN),
        JIT_GET_PTR_COMPLEX_MAKE(0.0, -0.0),
    };
    kernel(NULL, a, b, c);

    ASSERT_TRUE(JIT_GET_PTR_COMPARE_COMPLEX_IEEE(c, expected, 4),
                JIT_GET_PTR_COMPLEX_LABEL " null jitter leaves output untouched");
    JIT_GET_PTR_COMPLEX_DESTROY_FN(handle);
}

int main(void) {
    TEST_SUITE(JIT_GET_PTR_COMPLEX_LABEL "_basic");
    test_jit_get_ptr_complex_rejects_null_handle();
    test_jit_get_ptr_complex_returns_non_null_for_valid_handle();
    test_jit_get_ptr_complex_conjugate_numeric_result();
    test_jit_get_ptr_complex_kernel_ignores_null_jitter();
    print_test_summary(JIT_GET_PTR_COMPLEX_LABEL "_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
