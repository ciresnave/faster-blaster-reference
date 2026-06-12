#ifndef SPTRI_LABEL
#error "SPTRI_LABEL must be defined before including sptri_scalar_test_template.h"
#endif

#ifndef SPTRI_SCALAR_TYPE
#error "SPTRI_SCALAR_TYPE must be defined before including sptri_scalar_test_template.h"
#endif

#ifndef SPTRI_CALL
#error "SPTRI_CALL must be defined before including sptri_scalar_test_template.h"
#endif

#ifndef SPTRI_ZERO
#error "SPTRI_ZERO must be defined before including sptri_scalar_test_template.h"
#endif

#ifndef SPTRI_ONE
#error "SPTRI_ONE must be defined before including sptri_scalar_test_template.h"
#endif

#ifndef SPTRI_TWO
#error "SPTRI_TWO must be defined before including sptri_scalar_test_template.h"
#endif

#ifndef SPTRI_HALF
#error "SPTRI_HALF must be defined before including sptri_scalar_test_template.h"
#endif

#ifndef SPTRI_SENTINEL
#error "SPTRI_SENTINEL must be defined before including sptri_scalar_test_template.h"
#endif

#ifndef SPTRI_ASSERT_EQ
#error "SPTRI_ASSERT_EQ must be defined before including sptri_scalar_test_template.h"
#endif

static void SPTRI_TEST_INVALID_UPLO(void) {
    char uplo = 'X';
    int n = 1;
    int ipiv[1] = {1};
    int info = 123;
    SPTRI_SCALAR_TYPE ap[1] = {SPTRI_TWO};
    SPTRI_SCALAR_TYPE work[1] = {SPTRI_ZERO};

    TEST_CASE(SPTRI_LABEL ": invalid uplo sets info=-1");
    SPTRI_CALL(&uplo, &n, ap, ipiv, work, &info);
    ASSERT_EQ_INT(info, -1, SPTRI_LABEL " invalid uplo info");
}

static void SPTRI_TEST_INVALID_N(void) {
    char uplo = 'U';
    int n = -1;
    int ipiv[1] = {1};
    int info = 123;
    SPTRI_SCALAR_TYPE ap[1] = {SPTRI_TWO};
    SPTRI_SCALAR_TYPE work[1] = {SPTRI_ZERO};

    TEST_CASE(SPTRI_LABEL ": invalid n sets info=-2");
    SPTRI_CALL(&uplo, &n, ap, ipiv, work, &info);
    ASSERT_EQ_INT(info, -2, SPTRI_LABEL " invalid n info");
}

static void SPTRI_TEST_QUICK_RETURN(void) {
    char uplo = 'U';
    int n = 0;
    int ipiv[1] = {1};
    int info = -77;
    SPTRI_SCALAR_TYPE ap[1] = {SPTRI_SENTINEL};
    SPTRI_SCALAR_TYPE work[1] = {SPTRI_SENTINEL};

    TEST_CASE(SPTRI_LABEL ": n=0 quick return preserves buffers");
    SPTRI_CALL(&uplo, &n, ap, ipiv, work, &info);
    ASSERT_EQ_INT(info, 0, SPTRI_LABEL " n=0 info");
    SPTRI_ASSERT_EQ(ap[0], SPTRI_SENTINEL, SPTRI_LABEL " n=0 ap");
    SPTRI_ASSERT_EQ(work[0], SPTRI_SENTINEL, SPTRI_LABEL " n=0 work");
}

static void SPTRI_TEST_SINGULAR_DIAGONAL(void) {
    char uplo = 'U';
    int n = 1;
    int ipiv[1] = {1};
    int info = -77;
    SPTRI_SCALAR_TYPE ap[1] = {SPTRI_ZERO};
    SPTRI_SCALAR_TYPE work[1] = {SPTRI_SENTINEL};

    TEST_CASE(SPTRI_LABEL ": zero diagonal reports singular matrix");
    SPTRI_CALL(&uplo, &n, ap, ipiv, work, &info);
    ASSERT_EQ_INT(info, 1, SPTRI_LABEL " singular info");
}

static void SPTRI_TEST_ONE_BY_ONE_INVERSE(void) {
    char uplo = 'U';
    int n = 1;
    int ipiv[1] = {1};
    int info = -77;
    SPTRI_SCALAR_TYPE ap[1] = {SPTRI_TWO};
    SPTRI_SCALAR_TYPE work[1] = {SPTRI_ZERO};

    TEST_CASE(SPTRI_LABEL ": 1x1 packed factorization inverts to reciprocal");
    SPTRI_CALL(&uplo, &n, ap, ipiv, work, &info);
    ASSERT_EQ_INT(info, 0, SPTRI_LABEL " 1x1 info");
    SPTRI_ASSERT_EQ(ap[0], SPTRI_HALF, SPTRI_LABEL " 1x1 inverse");
}

static void SPTRI_RUN_TESTS(void) {
    TEST_SUITE(SPTRI_LABEL " basic");
    SPTRI_TEST_INVALID_UPLO();
    SPTRI_TEST_INVALID_N();
    SPTRI_TEST_QUICK_RETURN();
    SPTRI_TEST_SINGULAR_DIAGONAL();
    SPTRI_TEST_ONE_BY_ONE_INVERSE();
}
