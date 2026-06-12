#include "../../include/scalapack_reference.h"

#define SCALAPACK_PTSV_LABEL "pcptsv"
#define SCALAPACK_PTSV_REAL_TYPE float
#define SCALAPACK_PTSV_TYPE float _Complex
#define SCALAPACK_PTSV_VALUE(real, imag) (__builtin_complex((float)(real), (float)(imag)))
#define SCALAPACK_PTSV_REAL_VALUE(real) ((float)(real))
#define SCALAPACK_PTSV_ASSERT_EQ(actual, expected, label)                                                          \
    do {                                                                                                           \
        char real_label[128];                                                                                      \
        char imag_label[128];                                                                                      \
        snprintf(real_label, sizeof(real_label), "%s.real", (label));                                            \
        snprintf(imag_label, sizeof(imag_label), "%s.imag", (label));                                            \
        ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, real_label);                                     \
        ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, imag_label);                                     \
    } while (0)
#define SCALAPACK_PTSV_CALL(...) pcptsv_(__VA_ARGS__)
#define SCALAPACK_PTSV_SOLVE_D SCALAPACK_PTSV_REAL_VALUE(4.0), SCALAPACK_PTSV_REAL_VALUE(5.0)
#define SCALAPACK_PTSV_SOLVE_E SCALAPACK_PTSV_VALUE(1.0, 1.0)
#define SCALAPACK_PTSV_SOLVE_B SCALAPACK_PTSV_VALUE(5.0, 1.0), SCALAPACK_PTSV_VALUE(10.0, -3.0)
#define SCALAPACK_PTSV_SOLVE_EXPECTED_B SCALAPACK_PTSV_VALUE(1.0, 1.0), SCALAPACK_PTSV_VALUE(2.0, -1.0)
#define SCALAPACK_PTSV_MULTI_B SCALAPACK_PTSV_VALUE(5.0, 1.0), SCALAPACK_PTSV_VALUE(10.0, -3.0), SCALAPACK_PTSV_VALUE(1.0, -1.0), SCALAPACK_PTSV_VALUE(5.0, 0.0)
#define SCALAPACK_PTSV_MULTI_EXPECTED_B SCALAPACK_PTSV_VALUE(1.0, 1.0), SCALAPACK_PTSV_VALUE(2.0, -1.0), SCALAPACK_PTSV_VALUE(0.0, 0.0), SCALAPACK_PTSV_VALUE(1.0, 0.0)

#include "scalapack_pptsv_test_template.h"

