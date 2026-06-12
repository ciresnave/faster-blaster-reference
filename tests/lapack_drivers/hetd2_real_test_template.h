#ifndef HETD2_LABEL
#error "HETD2_LABEL must be defined before including hetd2_real_test_template.h"
#endif

#ifndef HETD2_REAL_TYPE
#error "HETD2_REAL_TYPE must be defined before including hetd2_real_test_template.h"
#endif

#ifndef HETD2_CALL
#error "HETD2_CALL must be defined before including hetd2_real_test_template.h"
#endif

#ifndef HETD2_ASSERT_REAL_EQ
#error "HETD2_ASSERT_REAL_EQ must be defined before including hetd2_real_test_template.h"
#endif

static void HETD2_TEST_NEGATIVE_N(void) {
    char uplo = 'U';
    int n = -1;
    HETD2_REAL_TYPE a[1] = {(HETD2_REAL_TYPE)0};
    int lda = 1;
    HETD2_REAL_TYPE d[1] = {(HETD2_REAL_TYPE)0};
    HETD2_REAL_TYPE e[1] = {(HETD2_REAL_TYPE)0};
    HETD2_REAL_TYPE tau[1] = {(HETD2_REAL_TYPE)0};
    int info = 0;

    TEST_CASE(HETD2_LABEL ": rejects negative n");
    HETD2_CALL(&uplo, &n, a, &lda, d, e, tau, &info);
    ASSERT_EQ_INT(-2, info, HETD2_LABEL " negative n info");
}

static void HETD2_TEST_INVALID_LDA(void) {
    char uplo = 'U';
    int n = 2;
    HETD2_REAL_TYPE a[2] = {
        (HETD2_REAL_TYPE)2,
        (HETD2_REAL_TYPE)0
    };
    int lda = 1;
    HETD2_REAL_TYPE d[2] = {(HETD2_REAL_TYPE)0, (HETD2_REAL_TYPE)0};
    HETD2_REAL_TYPE e[2] = {(HETD2_REAL_TYPE)0, (HETD2_REAL_TYPE)0};
    HETD2_REAL_TYPE tau[2] = {(HETD2_REAL_TYPE)0, (HETD2_REAL_TYPE)0};
    int info = 0;

    TEST_CASE(HETD2_LABEL ": rejects invalid lda");
    HETD2_CALL(&uplo, &n, a, &lda, d, e, tau, &info);
    ASSERT_EQ_INT(-4, info, HETD2_LABEL " invalid lda info");
}

static void HETD2_TEST_QUICK_RETURN(void) {
    char uplo = 'L';
    int n = 0;
    HETD2_REAL_TYPE a[1] = {(HETD2_REAL_TYPE)0};
    int lda = 1;
    HETD2_REAL_TYPE d[1] = {(HETD2_REAL_TYPE)7};
    HETD2_REAL_TYPE e[1] = {(HETD2_REAL_TYPE)8};
    HETD2_REAL_TYPE tau[1] = {(HETD2_REAL_TYPE)9};
    int info = -1;

    TEST_CASE(HETD2_LABEL ": quick return leaves outputs untouched");
    HETD2_CALL(&uplo, &n, a, &lda, d, e, tau, &info);
    ASSERT_EQ_INT(0, info, HETD2_LABEL " n=0 info");
    HETD2_ASSERT_REAL_EQ(d[0], (HETD2_REAL_TYPE)7, (HETD2_REAL_TYPE)0, HETD2_LABEL " n=0 d");
    HETD2_ASSERT_REAL_EQ(e[0], (HETD2_REAL_TYPE)8, (HETD2_REAL_TYPE)0, HETD2_LABEL " n=0 e");
    HETD2_ASSERT_REAL_EQ(tau[0], (HETD2_REAL_TYPE)9, (HETD2_REAL_TYPE)0, HETD2_LABEL " n=0 tau");
}

static void HETD2_TEST_DIAGONAL_EXTRACTION(void) {
    char uplo = 'U';
    int n = 2;
    HETD2_REAL_TYPE a[4] = {
        (HETD2_REAL_TYPE)2, (HETD2_REAL_TYPE)1,
        (HETD2_REAL_TYPE)1, (HETD2_REAL_TYPE)5
    };
    int lda = 2;
    HETD2_REAL_TYPE d[2] = {(HETD2_REAL_TYPE)-1, (HETD2_REAL_TYPE)-1};
    HETD2_REAL_TYPE e[2] = {(HETD2_REAL_TYPE)-1, (HETD2_REAL_TYPE)-1};
    HETD2_REAL_TYPE tau[2] = {(HETD2_REAL_TYPE)-1, (HETD2_REAL_TYPE)-1};
    int info = -1;

    TEST_CASE(HETD2_LABEL ": extracts diagonal of simple 2x2 input");
    HETD2_CALL(&uplo, &n, a, &lda, d, e, tau, &info);
    ASSERT_EQ_INT(0, info, HETD2_LABEL " diagonal extraction info");
    HETD2_ASSERT_REAL_EQ(d[0], (HETD2_REAL_TYPE)2, (HETD2_REAL_TYPE)0, HETD2_LABEL " d[0]");
    HETD2_ASSERT_REAL_EQ(d[1], (HETD2_REAL_TYPE)5, (HETD2_REAL_TYPE)0, HETD2_LABEL " d[1]");
    HETD2_ASSERT_REAL_EQ(e[0], (HETD2_REAL_TYPE)0, (HETD2_REAL_TYPE)0, HETD2_LABEL " e[0]");
    HETD2_ASSERT_REAL_EQ(tau[0], (HETD2_REAL_TYPE)0, (HETD2_REAL_TYPE)0, HETD2_LABEL " tau[0]");
}

static void HETD2_RUN_REAL_TESTS(void) {
    TEST_SUITE(HETD2_LABEL " basic");
    HETD2_TEST_NEGATIVE_N();
    HETD2_TEST_INVALID_LDA();
    HETD2_TEST_QUICK_RETURN();
    HETD2_TEST_DIAGONAL_EXTRACTION();
}

/* End of shared hetd2 tests. */
