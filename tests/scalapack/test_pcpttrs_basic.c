#include "../../include/scalapack_reference.h"

#define SCALAPACK_PTTRS_LABEL "pcpttrs"
#define SCALAPACK_PTTRS_REAL_TYPE float
#define SCALAPACK_PTTRS_TYPE float _Complex
#define SCALAPACK_PTTRS_VALUE(real, imag) (__builtin_complex((float)(real), (float)(imag)))
#define SCALAPACK_PTTRS_REAL_VALUE(real) ((float)(real))
#define SCALAPACK_PTTRS_ASSERT_EQ(actual, expected, label)                                                          \
    do {                                                                                                            \
        char real_label[128];                                                                                       \
        char imag_label[128];                                                                                       \
        snprintf(real_label, sizeof(real_label), "%s.real", (label));                                             \
        snprintf(imag_label, sizeof(imag_label), "%s.imag", (label));                                             \
        ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, real_label);                                      \
        ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, imag_label);                                      \
    } while (0)
#define SCALAPACK_PTTRS_UPLO 'L'
#define SCALAPACK_PTTRS_CALL(uplo, n, nrhs, d, e, je, b, ib, jb, descb, work, lwork, info) \
    pcpttrs_(uplo, n, nrhs, d, e, je, b, ib, jb, descb, work, lwork, info)
#define SCALAPACK_PTTRS_FACT_D SCALAPACK_PTTRS_REAL_VALUE(4.0), SCALAPACK_PTTRS_REAL_VALUE(4.5)
#define SCALAPACK_PTTRS_FACT_E SCALAPACK_PTTRS_VALUE(0.25, 0.25)
#define SCALAPACK_PTTRS_SOLVE_B SCALAPACK_PTTRS_VALUE(5.0, 1.0), SCALAPACK_PTTRS_VALUE(10.0, -3.0)
#define SCALAPACK_PTTRS_SOLVE_EXPECTED_B SCALAPACK_PTTRS_VALUE(1.0, 1.0), SCALAPACK_PTTRS_VALUE(2.0, -1.0)
#define SCALAPACK_PTTRS_MULTI_B SCALAPACK_PTTRS_VALUE(5.0, 1.0), SCALAPACK_PTTRS_VALUE(10.0, -3.0), SCALAPACK_PTTRS_VALUE(1.0, -1.0), SCALAPACK_PTTRS_VALUE(5.0, 0.0)
#define SCALAPACK_PTTRS_MULTI_EXPECTED_B SCALAPACK_PTTRS_VALUE(1.0, 1.0), SCALAPACK_PTTRS_VALUE(2.0, -1.0), SCALAPACK_PTTRS_VALUE(0.0, 0.0), SCALAPACK_PTTRS_VALUE(1.0, 0.0)
#define SCALAPACK_PTTRS_NEGATIVE_N_INFO -2
#define SCALAPACK_PTTRS_NEGATIVE_NRHS_INFO -3
#define SCALAPACK_PTTRS_INVALID_UPLO_INFO -1

#include "scalapack_pttrs_test_template.h"

