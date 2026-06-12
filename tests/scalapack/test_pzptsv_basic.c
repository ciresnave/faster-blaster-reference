#include "../../include/scalapack_reference.h"

#define SCALAPACK_PTSV_LABEL "pzptsv"
#define SCALAPACK_PTSV_REAL_TYPE double
#define SCALAPACK_PTSV_TYPE double _Complex
#define SCALAPACK_PTSV_VALUE(real, imag) (__builtin_complex((double)(real), (double)(imag)))
#define SCALAPACK_PTSV_REAL_VALUE(real) ((double)(real))
#define SCALAPACK_PTSV_ASSERT_EQ(actual, expected, label)                                                          \
    do {                                                                                                           \
        char real_label[128];                                                                                      \
        char imag_label[128];                                                                                      \
        snprintf(real_label, sizeof(real_label), "%s.real", (label));                                            \
        snprintf(imag_label, sizeof(imag_label), "%s.imag", (label));                                            \
        ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, real_label);                                       \
        ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, imag_label);                                       \
    } while (0)
#define SCALAPACK_PTSV_CALL(...) pzptsv_(__VA_ARGS__)
#define SCALAPACK_PTSV_SOLVE_D SCALAPACK_PTSV_REAL_VALUE(4.0), SCALAPACK_PTSV_REAL_VALUE(5.0)
#define SCALAPACK_PTSV_SOLVE_E SCALAPACK_PTSV_VALUE(1.0, 1.0)
#define SCALAPACK_PTSV_SOLVE_B SCALAPACK_PTSV_VALUE(5.0, 1.0), SCALAPACK_PTSV_VALUE(10.0, -3.0)
#define SCALAPACK_PTSV_SOLVE_EXPECTED_B SCALAPACK_PTSV_VALUE(1.0, 1.0), SCALAPACK_PTSV_VALUE(2.0, -1.0)
#define SCALAPACK_PTSV_MULTI_B SCALAPACK_PTSV_VALUE(5.0, 1.0), SCALAPACK_PTSV_VALUE(10.0, -3.0), SCALAPACK_PTSV_VALUE(1.0, -1.0), SCALAPACK_PTSV_VALUE(5.0, 0.0)
#define SCALAPACK_PTSV_MULTI_EXPECTED_B SCALAPACK_PTSV_VALUE(1.0, 1.0), SCALAPACK_PTSV_VALUE(2.0, -1.0), SCALAPACK_PTSV_VALUE(0.0, 0.0), SCALAPACK_PTSV_VALUE(1.0, 0.0)

#include "scalapack_pptsv_test_template.h"

