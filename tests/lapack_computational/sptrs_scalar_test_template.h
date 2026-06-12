#ifndef SPTRS_LABEL
#error "SPTRS_LABEL must be defined before including sptrs_scalar_test_template.h"
#endif

#ifndef SPTRS_SCALAR_TYPE
#error "SPTRS_SCALAR_TYPE must be defined before including sptrs_scalar_test_template.h"
#endif

#ifndef SPTRS_CALL
#error "SPTRS_CALL must be defined before including sptrs_scalar_test_template.h"
#endif

#ifndef SPTRS_ZERO
#error "SPTRS_ZERO must be defined before including sptrs_scalar_test_template.h"
#endif

#ifndef SPTRS_ONE
#error "SPTRS_ONE must be defined before including sptrs_scalar_test_template.h"
#endif

#ifndef SPTRS_TWO
#error "SPTRS_TWO must be defined before including sptrs_scalar_test_template.h"
#endif

#ifndef SPTRS_FOUR
#error "SPTRS_FOUR must be defined before including sptrs_scalar_test_template.h"
#endif

#ifndef SPTRS_SENTINEL
#error "SPTRS_SENTINEL must be defined before including sptrs_scalar_test_template.h"
#endif

#ifndef SPTRS_ASSERT_EQ
#error "SPTRS_ASSERT_EQ must be defined before including sptrs_scalar_test_template.h"
#endif

static void SPTRS_TEST_INVALID_UPLO(void) {
    char uplo = 'X';
    int n = 1;
    int nrhs = 1;
    int ipiv[1] = {1};
    int ldb = 1;
    int info = 123;
    SPTRS_SCALAR_TYPE ap[1] = {SPTRS_TWO};
    SPTRS_SCALAR_TYPE b[1] = {SPTRS_FOUR};

    TEST_CASE(SPTRS_LABEL ": invalid uplo sets info=-1");
    SPTRS_CALL(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
    ASSERT_EQ_INT(info, -1, SPTRS_LABEL " invalid uplo info");
}

static void SPTRS_TEST_INVALID_N(void) {
    char uplo = 'U';
    int n = -1;
    int nrhs = 1;
    int ipiv[1] = {1};
    int ldb = 1;
    int info = 123;
    SPTRS_SCALAR_TYPE ap[1] = {SPTRS_TWO};
    SPTRS_SCALAR_TYPE b[1] = {SPTRS_FOUR};

    TEST_CASE(SPTRS_LABEL ": invalid n sets info=-2");
    SPTRS_CALL(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
    ASSERT_EQ_INT(info, -2, SPTRS_LABEL " invalid n info");
}

static void SPTRS_TEST_INVALID_NRHS(void) {
    char uplo = 'U';
    int n = 1;
    int nrhs = -1;
    int ipiv[1] = {1};
    int ldb = 1;
    int info = 123;
    SPTRS_SCALAR_TYPE ap[1] = {SPTRS_TWO};
    SPTRS_SCALAR_TYPE b[1] = {SPTRS_FOUR};

    TEST_CASE(SPTRS_LABEL ": invalid nrhs sets info=-3");
    SPTRS_CALL(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
    ASSERT_EQ_INT(info, -3, SPTRS_LABEL " invalid nrhs info");
}

static void SPTRS_TEST_INVALID_LDB(void) {
    char uplo = 'U';
    int n = 2;
    int nrhs = 1;
    int ipiv[2] = {1, 2};
    int ldb = 1;
    int info = 123;
    SPTRS_SCALAR_TYPE ap[3] = {SPTRS_ONE, SPTRS_ZERO, SPTRS_ONE};
    SPTRS_SCALAR_TYPE b[2] = {SPTRS_ONE, SPTRS_ONE};

    TEST_CASE(SPTRS_LABEL ": invalid ldb sets info=-7");
    SPTRS_CALL(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
    ASSERT_EQ_INT(info, -7, SPTRS_LABEL " invalid ldb info");
}

static void SPTRS_TEST_QUICK_RETURN(void) {
    char uplo = 'U';
    int n = 0;
    int nrhs = 1;
    int ipiv[1] = {1};
    int ldb = 1;
    int info = -77;
    SPTRS_SCALAR_TYPE ap[1] = {SPTRS_SENTINEL};
    SPTRS_SCALAR_TYPE b[1] = {SPTRS_SENTINEL};

    TEST_CASE(SPTRS_LABEL ": n=0 quick return preserves rhs");
    SPTRS_CALL(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
    ASSERT_EQ_INT(info, 0, SPTRS_LABEL " quick return info");
    SPTRS_ASSERT_EQ(b[0], SPTRS_SENTINEL, SPTRS_LABEL " quick return rhs");
}

static void SPTRS_TEST_ONE_BY_ONE_SOLVE(void) {
    char uplo = 'U';
    int n = 1;
    int nrhs = 1;
    int ipiv[1] = {1};
    int ldb = 1;
    int info = -77;
    SPTRS_SCALAR_TYPE ap[1] = {SPTRS_TWO};
    SPTRS_SCALAR_TYPE b[1] = {SPTRS_FOUR};

    TEST_CASE(SPTRS_LABEL ": 1x1 packed solve returns reciprocal-scaled rhs");
    SPTRS_CALL(&uplo, &n, &nrhs, ap, ipiv, b, &ldb, &info);
    ASSERT_EQ_INT(info, 0, SPTRS_LABEL " 1x1 info");
    SPTRS_ASSERT_EQ(b[0], SPTRS_TWO, SPTRS_LABEL " 1x1 solution");
}

static void SPTRS_RUN_TESTS(void) {
    TEST_SUITE(SPTRS_LABEL " basic");
    SPTRS_TEST_INVALID_UPLO();
    SPTRS_TEST_INVALID_N();
    SPTRS_TEST_INVALID_NRHS();
    SPTRS_TEST_INVALID_LDB();
    SPTRS_TEST_QUICK_RETURN();
    SPTRS_TEST_ONE_BY_ONE_SOLVE();
}
