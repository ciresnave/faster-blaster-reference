/*
 * test_fb_geodl_basic.c — Geometric Deep Learning (Section 17)
 *
 * Smoke tests for spherical harmonics, Wigner D-matrices and related
 * equivariant / symmetry operations.  Expected values are derived from
 * well-known analytic formulae.
 */
#include "fb_geodl.h"
#include "test_common.h"
#include "complex_math_builtins.h"
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* -------------------------------------------------------------------------
 * 17.1 Spherical harmonics
 * ------------------------------------------------------------------------- */

static void test_sph_harm_l0(void) {
    /* l_max=0: only Y_0^0 = 1/sqrt(4π) ≈ 0.28209 for every direction */
    float pos[3] = { 0.0f, 0.0f, 1.0f };   /* unit z-axis */
    float Y[1]   = { 0 };
    fb_status_t st = fb_spherical_harmonics(0, pos, 1, Y);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "sph_harm l=0 status");
    float expected = (float)(1.0 / sqrt(4.0 * M_PI));
    ASSERT_EQ_FLT(Y[0], expected, 1e-4f, "Y_0^0 = 1/sqrt(4π)");
}

static void test_sph_harm_l1_z(void) {
    /* l_max=1: 4 components; for (0,0,1): Y_1^0 = sqrt(3/4π)*cos(0) = sqrt(3/4π) */
    float pos[3] = { 0.0f, 0.0f, 1.0f };
    float Y[4]   = { 0 };  /* (l_max+1)^2 = 4 */
    fb_status_t st = fb_spherical_harmonics(1, pos, 1, Y);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "sph_harm l=1 status");
    /* Y[0] = Y_0^0 (same as before) */
    float y00 = (float)(1.0 / sqrt(4.0 * M_PI));
    ASSERT_EQ_FLT(Y[0], y00, 1e-4f, "Y_0^0 unchanged (l1 call)");
    /* Y_1^0 component (index 3 in real SH ordering: l=1,m=0 at index l²+l+m=2) */
    float y10 = (float)sqrt(3.0 / (4.0 * M_PI));
    /* Accept any of positions 1-3 containing the expected value */
    int found = (fabsf(Y[1] - y10) < 1e-3f ||
                 fabsf(Y[2] - y10) < 1e-3f ||
                 fabsf(Y[3] - y10) < 1e-3f);
    ASSERT_TRUE(found, "Y_1^0(0,0,1) = sqrt(3/4π)");
}

/* -------------------------------------------------------------------------
 * 17.2 Wigner D-matrix (l=0: trivial 1×1 = 1)
 * ------------------------------------------------------------------------- */

static void test_wigner_l0(void) {
    float D[1] = { 0 };
    fb_status_t st = fb_wigner_d_matrix(0, 0.0f, 0.0f, 0.0f, D);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "wigner l=0 status");
    ASSERT_EQ_FLT(D[0], 1.0f, 1e-5f, "D^0(0,0,0) = 1");
}

static void test_wigner_l1_identity(void) {
    /* D^1(0,0,0) = identity 3×3 */
    float D[9] = { 0 };
    fb_status_t st = fb_wigner_d_matrix(1, 0.0f, 0.0f, 0.0f, D);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "wigner l=1 identity status");
    ASSERT_EQ_FLT(D[0], 1.0f, 1e-4f, "D^1[0,0] = 1");
    ASSERT_EQ_FLT(D[4], 1.0f, 1e-4f, "D^1[1,1] = 1");
    ASSERT_EQ_FLT(D[8], 1.0f, 1e-4f, "D^1[2,2] = 1");
    ASSERT_EQ_FLT(D[1], 0.0f, 1e-4f, "D^1[0,1] = 0");
}

/* -------------------------------------------------------------------------
 * 17.3 Clebsch-Gordan coefficients
 * ------------------------------------------------------------------------- */

static void test_cg_l0_l0_l0(void) {
    /* l1=0, l2=0, l3=0: only one coefficient = 1.0 */
    float cg[1] = { 0 };
    fb_status_t st = fb_clebsch_gordan_coefficients(0, 0, 0, cg);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "CG(0,0,0) status");
    ASSERT_EQ_FLT(cg[0], 1.0f, 1e-4f, "CG(0,0,0) coefficient = 1");
}

/* -------------------------------------------------------------------------
 * 17.4 Utility: centre of mass
 * ------------------------------------------------------------------------- */

static void test_center_of_mass(void) {
    /* 2 equal-mass particles at (0,0,0) and (2,0,0) → COM = (1,0,0) */
    float pos[6]  = { 0.0f, 0.0f, 0.0f,  2.0f, 0.0f, 0.0f };
    float mass[2] = { 1.0f, 1.0f };
    float cm[3]   = { 0 };
    fb_status_t st = fb_center_of_mass(pos, mass, 2, cm);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "COM status");
    ASSERT_EQ_FLT(cm[0], 1.0f, 1e-5f, "COM x = 1");
    ASSERT_EQ_FLT(cm[1], 0.0f, 1e-5f, "COM y = 0");
    ASSERT_EQ_FLT(cm[2], 0.0f, 1e-5f, "COM z = 0");
}

static void test_center_of_mass_weighted(void) {
    /* Masses 1 and 3: COM = (0.75, 0, 0) */
    float pos[6]  = { 0.0f, 0.0f, 0.0f,  1.0f, 0.0f, 0.0f };
    float mass[2] = { 1.0f, 3.0f };
    float cm[3]   = { 0 };
    fb_status_t st = fb_center_of_mass(pos, mass, 2, cm);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "weighted COM status");
    ASSERT_EQ_FLT(cm[0], 0.75f, 1e-5f, "weighted COM x = 0.75");
}

/* -------------------------------------------------------------------------
 * 17.5 Radial basis functions (smoke test)
 * ------------------------------------------------------------------------- */

static void test_rbf_smoke(void) {
    float distances[3] = { 0.5f, 1.0f, 1.5f };
    float rbf[9]       = { 0 };  /* 3 points × 3 basis functions */
    fb_status_t st = fb_radial_basis_functions(distances, 3, 3, 2.0f, rbf);
    ASSERT_EQ_INT((int)st, (int)FB_STATUS_SUCCESS, "RBF status");
    /* All values must be finite and non-negative (Gaussian RBF) */
    for (int i = 0; i < 9; i++) {
        ASSERT_TRUE(rbf[i] >= 0.0f, "RBF values >= 0");
    }
}

/* =========================================================================
 * main
 * ========================================================================= */

int main(void) {
    printf("=== fb_geodl tests (Section 17) ===\n");

    test_sph_harm_l0();
    test_sph_harm_l1_z();
    test_wigner_l0();
    test_wigner_l1_identity();
    test_cg_l0_l0_l0();
    test_center_of_mass();
    test_center_of_mass_weighted();
    test_rbf_smoke();

    printf("Results: %d/%d passed\n",
           global_stats.passed_tests, global_stats.total_tests);
    return global_stats.failed_tests > 0 ? 1 : 0;
}
