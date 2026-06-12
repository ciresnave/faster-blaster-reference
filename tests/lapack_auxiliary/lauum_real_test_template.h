#ifndef LAUUM_LABEL
#error "LAUUM_LABEL must be defined before including lauum_real_test_template.h"
#endif

#ifndef LAUUM_SCALAR_TYPE
#error "LAUUM_SCALAR_TYPE must be defined before including lauum_real_test_template.h"
#endif

#ifndef LAUUM_CALL
#error "LAUUM_CALL must be defined before including lauum_real_test_template.h"
#endif

#ifndef LAUUM_VALUE
#error "LAUUM_VALUE must be defined before including lauum_real_test_template.h"
#endif

#ifndef LAUUM_ASSERT_EQ
#error "LAUUM_ASSERT_EQ must be defined before including lauum_real_test_template.h"
#endif

static void LAUUM_TEST_INVALID_UPLO_ZERO_N(void) {
    char uplo = 'N';
    int n = 0;
    int lda = 1;
    int info = 123;
    LAUUM_SCALAR_TYPE a[1] = {LAUUM_VALUE(2.0)};

    TEST_CASE(LAUUM_LABEL ": invalid uplo is rejected even on n=0");
    LAUUM_CALL(&uplo, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, -1, LAUUM_LABEL " invalid uplo info");
}

static void LAUUM_TEST_NEGATIVE_N(void) {
    char uplo = 'U';
    int n = -1;
    int lda = 1;
    int info = 123;
    LAUUM_SCALAR_TYPE a[1] = {LAUUM_VALUE(2.0)};

    TEST_CASE(LAUUM_LABEL ": negative n sets info=-2");
    LAUUM_CALL(&uplo, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, -2, LAUUM_LABEL " negative n info");
}

static void LAUUM_TEST_INVALID_LDA(void) {
    char uplo = 'U';
    int n = 2;
    int lda = 1;
    int info = 123;
    LAUUM_SCALAR_TYPE a[4] = {
        LAUUM_VALUE(2.0), LAUUM_VALUE(0.0),
        LAUUM_VALUE(1.0), LAUUM_VALUE(3.0)
    };

    TEST_CASE(LAUUM_LABEL ": invalid lda sets info=-4");
    LAUUM_CALL(&uplo, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, -4, LAUUM_LABEL " invalid lda info");
}

static void LAUUM_TEST_QUICK_RETURN(void) {
    char uplo = 'U';
    int n = 0;
    int lda = 1;
    int info = -77;
    LAUUM_SCALAR_TYPE a[1] = {LAUUM_VALUE(9.0)};

    TEST_CASE(LAUUM_LABEL ": valid n=0 quick return leaves matrix unchanged");
    LAUUM_CALL(&uplo, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, 0, LAUUM_LABEL " quick return info");
    LAUUM_ASSERT_EQ(a[0], LAUUM_VALUE(9.0), LAUUM_LABEL " quick return matrix");
}

static void LAUUM_TEST_UPPER_2X2(void) {
    char uplo = 'U';
    int n = 2;
    int lda = 2;
    int info = -77;
    LAUUM_SCALAR_TYPE a[4] = {
        LAUUM_VALUE(2.0), LAUUM_VALUE(0.0),
        LAUUM_VALUE(1.0), LAUUM_VALUE(3.0)
    };

    TEST_CASE(LAUUM_LABEL ": upper 2x2 product matches U*U^T");
    LAUUM_CALL(&uplo, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, 0, LAUUM_LABEL " upper info");
    LAUUM_ASSERT_EQ(a[0], LAUUM_VALUE(5.0), LAUUM_LABEL " upper (0,0)");
    LAUUM_ASSERT_EQ(a[2], LAUUM_VALUE(3.0), LAUUM_LABEL " upper (0,1)");
    LAUUM_ASSERT_EQ(a[3], LAUUM_VALUE(9.0), LAUUM_LABEL " upper (1,1)");
}

static void LAUUM_TEST_LOWER_2X2(void) {
    char uplo = 'L';
    int n = 2;
    int lda = 2;
    int info = -77;
    LAUUM_SCALAR_TYPE a[4] = {
        LAUUM_VALUE(2.0), LAUUM_VALUE(1.0),
        LAUUM_VALUE(0.0), LAUUM_VALUE(3.0)
    };

    TEST_CASE(LAUUM_LABEL ": lower 2x2 product matches L^T*L");
    LAUUM_CALL(&uplo, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, 0, LAUUM_LABEL " lower info");
    LAUUM_ASSERT_EQ(a[0], LAUUM_VALUE(5.0), LAUUM_LABEL " lower (0,0)");
    LAUUM_ASSERT_EQ(a[1], LAUUM_VALUE(3.0), LAUUM_LABEL " lower (1,0)");
    LAUUM_ASSERT_EQ(a[3], LAUUM_VALUE(9.0), LAUUM_LABEL " lower (1,1)");
}

static void LAUUM_RUN_REAL_TESTS(void) {
    TEST_SUITE(LAUUM_LABEL " basic");
    LAUUM_TEST_INVALID_UPLO_ZERO_N();
    LAUUM_TEST_NEGATIVE_N();
    LAUUM_TEST_INVALID_LDA();
    LAUUM_TEST_QUICK_RETURN();
    LAUUM_TEST_UPPER_2X2();
    LAUUM_TEST_LOWER_2X2();
}
