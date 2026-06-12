#include "../test_common.h"

#ifndef GESVD_LABEL
#error "GESVD_LABEL must be defined before including gesvd_complex_test_template.h"
#endif

#ifndef GESVD_REAL_TYPE
#error "GESVD_REAL_TYPE must be defined before including gesvd_complex_test_template.h"
#endif

#ifndef GESVD_COMPLEX_TYPE
#error "GESVD_COMPLEX_TYPE must be defined before including gesvd_complex_test_template.h"
#endif

#ifndef GESVD_CALL
#error "GESVD_CALL must be defined before including gesvd_complex_test_template.h"
#endif

#ifndef GESVD_VALUE
#error "GESVD_VALUE must be defined before including gesvd_complex_test_template.h"
#endif

#ifndef GESVD_QUERY_VALUE
#error "GESVD_QUERY_VALUE must be defined before including gesvd_complex_test_template.h"
#endif

static void GESVD_TEST_INVALID_JOBU(void) {
    char jobu = 'X';
    char jobvt = 'N';
    int m = 1;
    int n = 1;
    int lda = 1;
    int ldu = 1;
    int ldvt = 1;
    GESVD_COMPLEX_TYPE a[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_REAL_TYPE s[1] = {0};
    GESVD_COMPLEX_TYPE u[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_COMPLEX_TYPE vt[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_COMPLEX_TYPE work[8] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_REAL_TYPE rwork[8] = {0};
    int lwork = 8;
    int info = 0;

    TEST_CASE(GESVD_LABEL ": invalid jobu is rejected");
    GESVD_CALL(&jobu, &jobvt, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, -1, GESVD_LABEL " should reject invalid jobu with info=-1");
}

static void GESVD_TEST_INVALID_JOBVT(void) {
    char jobu = 'N';
    char jobvt = 'X';
    int m = 1;
    int n = 1;
    int lda = 1;
    int ldu = 1;
    int ldvt = 1;
    GESVD_COMPLEX_TYPE a[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_REAL_TYPE s[1] = {0};
    GESVD_COMPLEX_TYPE u[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_COMPLEX_TYPE vt[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_COMPLEX_TYPE work[8] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_REAL_TYPE rwork[8] = {0};
    int lwork = 8;
    int info = 0;

    TEST_CASE(GESVD_LABEL ": invalid jobvt is rejected");
    GESVD_CALL(&jobu, &jobvt, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, -2, GESVD_LABEL " should reject invalid jobvt with info=-2");
}

static void GESVD_TEST_INVALID_M(void) {
    char jobu = 'N';
    char jobvt = 'N';
    int m = -1;
    int n = 1;
    int lda = 1;
    int ldu = 1;
    int ldvt = 1;
    GESVD_COMPLEX_TYPE a[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_REAL_TYPE s[1] = {0};
    GESVD_COMPLEX_TYPE u[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_COMPLEX_TYPE vt[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_COMPLEX_TYPE work[8] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_REAL_TYPE rwork[8] = {0};
    int lwork = 8;
    int info = 0;

    TEST_CASE(GESVD_LABEL ": negative m is rejected");
    GESVD_CALL(&jobu, &jobvt, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, -3, GESVD_LABEL " should reject negative m with info=-3");
}

static void GESVD_TEST_INVALID_N(void) {
    char jobu = 'N';
    char jobvt = 'N';
    int m = 1;
    int n = -1;
    int lda = 1;
    int ldu = 1;
    int ldvt = 1;
    GESVD_COMPLEX_TYPE a[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_REAL_TYPE s[1] = {0};
    GESVD_COMPLEX_TYPE u[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_COMPLEX_TYPE vt[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_COMPLEX_TYPE work[8] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_REAL_TYPE rwork[8] = {0};
    int lwork = 8;
    int info = 0;

    TEST_CASE(GESVD_LABEL ": negative n is rejected");
    GESVD_CALL(&jobu, &jobvt, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, -4, GESVD_LABEL " should reject negative n with info=-4");
}

static void GESVD_TEST_INVALID_LDA(void) {
    char jobu = 'N';
    char jobvt = 'N';
    int m = 2;
    int n = 1;
    int lda = 1;
    int ldu = 1;
    int ldvt = 1;
    GESVD_COMPLEX_TYPE a[2] = {GESVD_VALUE(0.0, 0.0), GESVD_VALUE(0.0, 0.0)};
    GESVD_REAL_TYPE s[1] = {0};
    GESVD_COMPLEX_TYPE u[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_COMPLEX_TYPE vt[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_COMPLEX_TYPE work[8] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_REAL_TYPE rwork[8] = {0};
    int lwork = 8;
    int info = 0;

    TEST_CASE(GESVD_LABEL ": short lda is rejected");
    GESVD_CALL(&jobu, &jobvt, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, -6, GESVD_LABEL " should reject short lda with info=-6");
}

static void GESVD_TEST_INVALID_LWORK(void) {
    char jobu = 'N';
    char jobvt = 'N';
    int m = 1;
    int n = 1;
    int lda = 1;
    int ldu = 1;
    int ldvt = 1;
    GESVD_COMPLEX_TYPE a[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_REAL_TYPE s[1] = {0};
    GESVD_COMPLEX_TYPE u[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_COMPLEX_TYPE vt[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_COMPLEX_TYPE work[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_REAL_TYPE rwork[8] = {0};
    int lwork = 0;
    int info = 0;

    TEST_CASE(GESVD_LABEL ": short lwork is rejected");
    GESVD_CALL(&jobu, &jobvt, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, -13, GESVD_LABEL " should reject short lwork with info=-13");
}

static void GESVD_TEST_WORKSPACE_QUERY(void) {
    char jobu = 'N';
    char jobvt = 'N';
    int m = 2;
    int n = 2;
    int lda = 2;
    int ldu = 1;
    int ldvt = 1;
    GESVD_COMPLEX_TYPE a[4] = {GESVD_VALUE(0.0, 0.0), GESVD_VALUE(0.0, 0.0), GESVD_VALUE(0.0, 0.0), GESVD_VALUE(0.0, 0.0)};
    GESVD_REAL_TYPE s[2] = {0, 0};
    GESVD_COMPLEX_TYPE u[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_COMPLEX_TYPE vt[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_COMPLEX_TYPE work[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_REAL_TYPE rwork[8] = {0};
    int lwork = -1;
    int info = 0;

    TEST_CASE(GESVD_LABEL ": workspace query reports positive sizes");
    GESVD_CALL(&jobu, &jobvt, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, 0, GESVD_LABEL " workspace query should succeed");
    ASSERT_TRUE(GESVD_QUERY_VALUE(work) > (GESVD_REAL_TYPE)0, "workspace query should return a positive size");
}

static void GESVD_TEST_ZERO_SIZE(void) {
    char jobu = 'N';
    char jobvt = 'N';
    int m = 0;
    int n = 0;
    int lda = 1;
    int ldu = 1;
    int ldvt = 1;
    GESVD_COMPLEX_TYPE a[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_REAL_TYPE s[1] = {(GESVD_REAL_TYPE)-1};
    GESVD_COMPLEX_TYPE u[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_COMPLEX_TYPE vt[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_COMPLEX_TYPE work[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_REAL_TYPE rwork[8] = {0};
    int lwork = 1;
    int info = 0;

    TEST_CASE(GESVD_LABEL ": zero-size quick return succeeds");
    GESVD_CALL(&jobu, &jobvt, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, 0, GESVD_LABEL " zero-size case should succeed");
    ASSERT_EQ_DBL((double)s[0], -1.0, 1e-12, GESVD_LABEL " zero-size case should preserve S buffer");
}

static void GESVD_TEST_DIAGONAL_SINGULAR_VALUES(void) {
    char jobu = 'N';
    char jobvt = 'N';
    int m = 2;
    int n = 2;
    int lda = 2;
    int ldu = 1;
    int ldvt = 1;
    GESVD_COMPLEX_TYPE a[4] = {
        GESVD_VALUE(3.0, 0.0), GESVD_VALUE(0.0, 0.0),
        GESVD_VALUE(0.0, 0.0), GESVD_VALUE(2.0, 0.0)
    };
    GESVD_REAL_TYPE s[2] = {0, 0};
    GESVD_COMPLEX_TYPE u[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_COMPLEX_TYPE vt[1] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_COMPLEX_TYPE work[64] = {GESVD_VALUE(0.0, 0.0)};
    GESVD_REAL_TYPE rwork[16] = {0};
    int lwork = 64;
    int info = 0;

    TEST_CASE(GESVD_LABEL ": diagonal 2x2 matrix yields expected singular values");
    GESVD_CALL(&jobu, &jobvt, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, rwork, &info);
    ASSERT_EQ_INT(info, 0, GESVD_LABEL " diagonal 2x2 SVD should succeed");
    ASSERT_EQ_DBL((double)s[0], 3.0, 1e-4, GESVD_LABEL " sigma_0 should equal 3");
    ASSERT_EQ_DBL((double)s[1], 2.0, 1e-4, GESVD_LABEL " sigma_1 should equal 2");
}

static void GESVD_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(GESVD_LABEL " basic");
    GESVD_TEST_INVALID_JOBU();
    GESVD_TEST_INVALID_JOBVT();
    GESVD_TEST_INVALID_M();
    GESVD_TEST_INVALID_N();
    GESVD_TEST_INVALID_LDA();
    GESVD_TEST_INVALID_LWORK();
    GESVD_TEST_WORKSPACE_QUERY();
    GESVD_TEST_ZERO_SIZE();
    GESVD_TEST_DIAGONAL_SINGULAR_VALUES();
}
