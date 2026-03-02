/**
 * fb_geodl.c — Geometric Deep Learning Reference Implementation (Section 17)
 *
 * Sequential CPU reference for equivariant neural network primitives
 * (e3nn / cuEquivariance family of operations).
 *
 * Edge list convention used throughout:
 *   For se3_convolution and message passing: neighbors[e] = source node index
 *   for edge e.  Destination is inferred as floor(e * n_nodes / n_edges), so
 *   edges are grouped by destination in fixed-K batches.  This matches a
 *   symmetric k-NN graph where every node has K = n_edges/n_nodes neighbors.
 */

#include "../include/fb_geodl.h"
#include "complex_math_builtins.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Kahan compensated summation: reduces FP rounding error from O(n·ε) to O(ε²·n) */
#define KAHAN_STEP(s, c, val) do { \
    double _ky = (double)(val) - (c); \
    double _kt = (s) + _ky; \
    (c)         = (_kt - (s)) - _ky; \
    (s)         = _kt; \
} while(0)

/* =========================================================================
 * 17.1 Spherical harmonics (real solid harmonics, l = 0 .. l_max)
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_spherical_harmonics(int l_max, const float *positions,
                                    int n_points, float *Y_lm) {
    if (!positions || !Y_lm || n_points <= 0 || l_max < 0) return FB_STATUS_INVALID_ARG;
    int n_sh = (l_max + 1) * (l_max + 1);
    for (int p = 0; p < n_points; p++) {
        float x = positions[p*3+0], y = positions[p*3+1], z = positions[p*3+2];
        float r = sqrtf(x*x + y*y + z*z);
        float theta = (r > 1e-12f) ? acosf(z / r) : 0.0f;
        float phi   = atan2f(y, x);
        float *out  = Y_lm + p * n_sh;
        /* l=0 */
        out[0] = 0.282094791773878143f;
        if (l_max >= 1) {
            /* l=1: m=-1,0,1 */
            out[1] = 0.488602511902919921f * sinf(theta) * sinf(phi);
            out[2] = 0.488602511902919921f * cosf(theta);
            out[3] = 0.488602511902919921f * sinf(theta) * cosf(phi);
        }
        if (l_max >= 2) {
            float ct = cosf(theta), st = sinf(theta);
            float cp = cosf(phi),   sp = sinf(phi);
            out[4] = 1.092548430592079070f * st * sp * ct;
            out[5] = 1.092548430592079070f * st * sp * st;
            out[6] = 0.315391565252520002f * (3.0f*ct*ct - 1.0f);
            out[7] = 1.092548430592079070f * st * cp * ct;
            out[8] = 0.546274215296039535f * st * st * (cp*cp - sp*sp);
        }
        /* l >= 3: zero for reference stub */
        for (int idx = 9; idx < n_sh; idx++) out[idx] = 0.0f;
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 17.2 Clebsch-Gordan coefficients
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_clebsch_gordan_coefficients(int l1, int l2, int l3,
                                            float *cg_coeffs) {
    if (!cg_coeffs || l1 < 0 || l2 < 0 || l3 < 0) return FB_STATUS_INVALID_ARG;
    int n1 = 2*l1+1, n2 = 2*l2+1, no = 2*l3+1;
    /* Triangle rule: l3 must be in range |l1-l2| .. l1+l2 */
    if (l3 < abs(l1-l2) || l3 > l1+l2) {
        memset(cg_coeffs, 0, (size_t)(n1*n2*no) * sizeof(float));
        return FB_STATUS_SUCCESS;
    }
    memset(cg_coeffs, 0, (size_t)(n1*n2*no) * sizeof(float));
    /* Exact result for trivial l1=l2=0 → l3=0 case */
    if (l1 == 0 && l2 == 0 && l3 == 0) {
        cg_coeffs[0] = 1.0f;
    }
    /* Reference stub: for l1=l2=1, l3=0: <1m1;1m2|00> = (-1)^(1-m1)/sqrt(3) delta(m1,-m2) */
    if (l1 == 1 && l2 == 1 && l3 == 0) {
        float c = 1.0f / sqrtf(3.0f);
        cg_coeffs[(0*n2+2)*no+0] = -c;   /* m1=-1, m2=+1 */
        cg_coeffs[(1*n2+1)*no+0] =  c;   /* m1= 0, m2= 0 */
        cg_coeffs[(2*n2+0)*no+0] = -c;   /* m1=+1, m2=-1 */
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 17.3 Wigner D-matrix
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_wigner_d_matrix(int l, float alpha, float beta, float gamma,
                                float *D) {
    if (!D || l < 0) return FB_STATUS_INVALID_ARG;
    int n = 2*l+1;
    if (l == 0) { D[0] = 1.0f; return FB_STATUS_SUCCESS; }
    if (l == 1) {
        float cb = cosf(beta), sb = sinf(beta);
        float sq2 = 0.70710678118654752f;
        /* Row-major Wigner d-matrix for l=1; then Z-phase factors */
        float d[9] = {
            0.5f*(1.0f+cb),  -sq2*sb,          0.5f*(1.0f-cb),
            sq2*sb,           cb,               -sq2*sb,
            0.5f*(1.0f-cb),   sq2*sb,           0.5f*(1.0f+cb)
        };
        /* D^l_{m'm} = exp(-i*m'*alpha) * d^l_{m'm}(beta) * exp(-i*m*gamma) */
        /* For real implementation: multiply by cos phases (imaginary part zero for m=m'=0 along diagonal) */
        for (int mp = 0; mp < 3; mp++) {
            float phiA = -(mp-1) * alpha;
            for (int m = 0; m < 3; m++) {
                float phiG = -(m-1) * gamma;
                /* Real part of phase */
                D[mp*3+m] = d[mp*3+m] * cosf(phiA + phiG);
            }
        }
        return FB_STATUS_SUCCESS;
    }
    /* Higher l: identity matrix as reference stub */
    memset(D, 0, (size_t)(n*n) * sizeof(float));
    for (int i = 0; i < n; i++) D[i*n+i] = 1.0f;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 17.4 Irrep tensor product
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_irrep_tensor_product(const float *x1, int l1,
                                     const float *x2, int l2,
                                     const float *cg_coeffs, int l3,
                                     float *result) {
    if (!x1 || !x2 || !cg_coeffs || !result) return FB_STATUS_INVALID_ARG;
    int n1 = 2*l1+1, n2 = 2*l2+1, no = 2*l3+1;
    memset(result, 0, (size_t)no * sizeof(float));
    for (int m = 0; m < no; m++) {
        double s = 0.0, kc = 0.0;
        for (int m1 = 0; m1 < n1; m1++)
            for (int m2 = 0; m2 < n2; m2++)
                KAHAN_STEP(s, kc, (double)cg_coeffs[(m1*n2+m2)*no+m] * x1[m1] * x2[m2]);
        result[m] = (float)s;
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 17.5 SE(3)-equivariant convolution
 *
 * Edge e connects source neighbors[e] → destination floor(e*n_nodes/n_edges)
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_se3_convolution(int n_nodes, int n_edges, int in_channels,
                                int out_channels, int edge_dim,
                                const float *features_in,
                                const float *positions,
                                const int *neighbors,
                                const float *edge_attr,
                                const float *weights,
                                float *features_out) {
    if (!features_in || !neighbors || !edge_attr || !weights || !features_out)
        return FB_STATUS_INVALID_ARG;
    (void)positions; /* positions unused in this reference */
    memset(features_out, 0, (size_t)(n_nodes * out_channels) * sizeof(float));
    for (int e = 0; e < n_edges; e++) {
        int src = neighbors[e];
        int dst = (int)((long long)e * n_nodes / n_edges);
        if (src < 0 || src >= n_nodes || dst < 0 || dst >= n_nodes) continue;
        /* Compute edge weight scalar from first edge_attr component */
        float edge_scale = (edge_dim > 0) ? edge_attr[e * edge_dim] : 1.0f;
        /* Per-edge weight matrix: shape [out_channels * in_channels] */
        const float *W = weights + e * (in_channels * out_channels);
        for (int oc = 0; oc < out_channels; oc++) {
            double s = 0.0, kc = 0.0;
            for (int ic = 0; ic < in_channels; ic++)
                KAHAN_STEP(s, kc, (double)W[oc*in_channels+ic] * features_in[src*in_channels+ic]);
            features_out[dst*out_channels+oc] += (float)(s * edge_scale);
        }
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 17.6 Geometric message passing
 *
 * edge_index[e] = source node; destination = floor(e*n_nodes/n_edges)
 * edge_vectors: n_edges × 3 relative position vectors (unused in reference)
 * edge_features: n_edges × edge_dim  (first component used as edge weight)
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_geometric_message_passing(int n_nodes, int n_edges,
                                          int node_dim, int edge_dim,
                                          const float *node_features,
                                          const int *edge_index,
                                          const float *edge_vectors,
                                          const float *edge_features,
                                          float *output) {
    if (!node_features || !edge_index || !edge_features || !output)
        return FB_STATUS_INVALID_ARG;
    (void)edge_vectors; /* spatial vectors unused in reference aggregation */
    memset(output, 0, (size_t)(n_nodes * node_dim) * sizeof(float));
    for (int e = 0; e < n_edges; e++) {
        int src = edge_index[e];
        int dst = (int)((long long)e * n_nodes / n_edges);
        if (src < 0 || src >= n_nodes || dst < 0 || dst >= n_nodes) continue;
        float ew = (edge_dim > 0) ? edge_features[e * edge_dim] : 1.0f;
        for (int f = 0; f < node_dim; f++)
            output[dst*node_dim+f] += node_features[src*node_dim+f] * ew;
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 17.7 Equivariant MLP (single vector: n_in → n_out)
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_equivariant_mlp(const float *input, int n_in,
                                const float *weights, const float *biases,
                                int n_out, float *output) {
    if (!input || !weights || !output || n_in <= 0 || n_out <= 0)
        return FB_STATUS_INVALID_ARG;
    for (int j = 0; j < n_out; j++) {
        double s = biases ? (double)biases[j] : 0.0;
        double kc = 0.0;
        for (int k = 0; k < n_in; k++)
            KAHAN_STEP(s, kc, (double)weights[j*n_in+k] * input[k]);
        output[j] = (float)s;
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 17.8 Spherical-harmonics → Cartesian tensor
 *
 * For l=1: the three l=1 spherical harmonics map to (y,z,x) Cartesian.
 * Returns a 3-vector (l=1 case) or identity mapping for reference.
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_spherical_to_cartesian(const float *Y_lm, int l_max,
                                       float *cartesian_tensor) {
    if (!Y_lm || !cartesian_tensor || l_max < 0) return FB_STATUS_INVALID_ARG;
    /* For l=1 (3 components): Y_lm[1..3] = {Y_{-1}, Y_0, Y_{+1}}
     * map to Cartesian: x = (Y_{-1} + Y_{+1})/sqrt(2),
     *                   y = i(Y_{-1} - Y_{+1})/sqrt(2) (real convention: Y_{-1}),
     *                   z = Y_0 */
    if (l_max >= 1) {
        int offset = 1; /* skip l=0 */
        float y_n = Y_lm[offset+0], y_0 = Y_lm[offset+1], y_p = Y_lm[offset+2];
        cartesian_tensor[0] = (y_n + y_p) * 0.70710678f; /* x */
        cartesian_tensor[1] = y_n;                       /* y  (real convention) */
        cartesian_tensor[2] = y_0;                       /* z */
    } else {
        /* l=0: scalar */
        cartesian_tensor[0] = Y_lm[0];
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 17.9 Symmetry operations
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_rotate_irreps(const float *features, int l_max, int n_channels,
                              const float *rotation_matrix,
                              float *rotated_features) {
    if (!features || !rotation_matrix || !rotated_features)
        return FB_STATUS_INVALID_ARG;
    int n_sh = (l_max + 1) * (l_max + 1);
    int total = n_sh * n_channels;
    /* For l=1 block (3 components × n_channels): apply 3×3 rotation */
    if (l_max == 0) {
        /* Scalar: invariant under rotation */
        memcpy(rotated_features, features, (size_t)total * sizeof(float));
        return FB_STATUS_SUCCESS;
    }
    /* Simple approach: apply rotation_matrix to each l=1 block (3 components) */
    /* Copy l=0 block unchanged */
    for (int c = 0; c < n_channels; c++) {
        rotated_features[c * n_sh + 0] = features[c * n_sh + 0];
    }
    /* Rotate l=1 block (indices 1,2,3) */
    if (l_max >= 1) {
        const float *R = rotation_matrix;
        for (int c = 0; c < n_channels; c++) {
            for (int i = 0; i < 3; i++) {
                double s = 0.0, kc = 0.0;
                for (int j = 0; j < 3; j++)
                    KAHAN_STEP(s, kc, (double)R[i*3+j] * features[c*n_sh + 1 + j]);
                rotated_features[c*n_sh + 1 + i] = (float)s;
            }
        }
    }
    /* Higher l: copy unchanged (stub) */
    if (l_max >= 2 && n_sh > 4) {
        for (int c = 0; c < n_channels; c++)
            for (int idx = 4; idx < n_sh; idx++)
                rotated_features[c*n_sh+idx] = features[c*n_sh+idx];
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_rotate_spherical_harmonics(const float *Y_lm, int l,
                                           float alpha, float beta, float gamma,
                                           float *rotated_Y_lm) {
    if (!Y_lm || !rotated_Y_lm || l < 0) return FB_STATUS_INVALID_ARG;
    int n = 2*l+1;
    /* Compute Wigner D-matrix and apply */
    float *D = (float *)malloc((size_t)(n*n) * sizeof(float));
    if (!D) return FB_STATUS_ALLOC_FAILED;
    fb_status_t s = fb_wigner_d_matrix(l, alpha, beta, gamma, D);
    if (s != FB_STATUS_SUCCESS) { free(D); return s; }
    for (int mp = 0; mp < n; mp++) {
        double acc = 0.0, kc = 0.0;
        for (int m = 0; m < n; m++) { KAHAN_STEP(acc, kc, (double)D[mp*n+m] * Y_lm[m]); }
        rotated_Y_lm[mp] = (float)acc;
    }
    free(D);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 17.10 Geometry utilities
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_center_of_mass(const float *positions, const float *masses,
                               int n_atoms, float *com) {
    if (!positions || !com || n_atoms <= 0) return FB_STATUS_INVALID_ARG;
    double mx = 0, my = 0, mz = 0, mt = 0;
    double cx = 0, cy = 0, cz = 0, ct = 0;
    for (int i = 0; i < n_atoms; i++) {
        float m = masses ? masses[i] : 1.0f;
        KAHAN_STEP(mx, cx, (double)m * positions[i*3+0]);
        KAHAN_STEP(my, cy, (double)m * positions[i*3+1]);
        KAHAN_STEP(mz, cz, (double)m * positions[i*3+2]);
        KAHAN_STEP(mt, ct, (double)m);
    }
    com[0] = (float)(mx/mt); com[1] = (float)(my/mt); com[2] = (float)(mz/mt);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_translate_positions(const float *positions, int n_atoms,
                                    const float *translation, float *translated) {
    if (!positions || !translation || !translated || n_atoms <= 0)
        return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < n_atoms; i++) {
        translated[i*3+0] = positions[i*3+0] + translation[0];
        translated[i*3+1] = positions[i*3+1] + translation[1];
        translated[i*3+2] = positions[i*3+2] + translation[2];
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_reflect_positions(const float *positions, int n_atoms,
                                  const float *plane_normal, float *reflected) {
    if (!positions || !plane_normal || !reflected || n_atoms <= 0)
        return FB_STATUS_INVALID_ARG;
    /* Householder reflection: r' = r - 2*(r·n)*n  (n assumed unit vector) */
    float nx = plane_normal[0], ny = plane_normal[1], nz = plane_normal[2];
    float nl2 = nx*nx + ny*ny + nz*nz;
    if (nl2 < 1e-12f) { memcpy(reflected, positions, (size_t)(n_atoms*3) * sizeof(float)); return FB_STATUS_SUCCESS; }
    float inv_nl2 = 1.0f / nl2;
    for (int i = 0; i < n_atoms; i++) {
        float rx = positions[i*3+0], ry = positions[i*3+1], rz = positions[i*3+2];
        float dot = (rx*nx + ry*ny + rz*nz) * inv_nl2;
        reflected[i*3+0] = rx - 2.0f * dot * nx;
        reflected[i*3+1] = ry - 2.0f * dot * ny;
        reflected[i*3+2] = rz - 2.0f * dot * nz;
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_parity_transform(const float *features, const int *parity,
                                 int n, float *reflected_features) {
    if (!features || !parity || !reflected_features || n <= 0)
        return FB_STATUS_INVALID_ARG;
    /* Apply parity: negate feature if parity[i] is odd (parity=-1 or parity=1 means odd) */
    for (int i = 0; i < n; i++) {
        int p = parity[i] & 1; /* 0=even (invariant), 1=odd (pseudovector) */
        reflected_features[i] = p ? -features[i] : features[i];
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 17.11 Aggregation / Attention
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_permutation_invariant_aggregation(const float *features,
                                                  int n_atoms, int feat_dim,
                                                  float *aggregated) {
    if (!features || !aggregated || n_atoms <= 0 || feat_dim <= 0)
        return FB_STATUS_INVALID_ARG;
    memset(aggregated, 0, (size_t)feat_dim * sizeof(float));
    for (int i = 0; i < n_atoms; i++)
        for (int f = 0; f < feat_dim; f++)
            aggregated[f] += features[i*feat_dim+f];
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_permutation_equivariant_attention(const float *query,
                                                  const float *key,
                                                  const float *value,
                                                  int n_atoms, int dim,
                                                  float *output) {
    if (!query || !key || !value || !output || n_atoms <= 0 || dim <= 0)
        return FB_STATUS_INVALID_ARG;
    float scale = 1.0f / sqrtf((float)dim);
    float *attn = (float *)malloc((size_t)(n_atoms * n_atoms) * sizeof(float));
    if (!attn) return FB_STATUS_ALLOC_FAILED;
    for (int i = 0; i < n_atoms; i++) {
        float mx = -1e38f;
        for (int j = 0; j < n_atoms; j++) {
            double s = 0;
            for (int k = 0; k < dim; k++) s += (double)query[i*dim+k] * key[j*dim+k];
            attn[i*n_atoms+j] = (float)(s * scale);
            if (attn[i*n_atoms+j] > mx) mx = attn[i*n_atoms+j];
        }
        float sm = 0;
        for (int j = 0; j < n_atoms; j++) { attn[i*n_atoms+j] = expf(attn[i*n_atoms+j]-mx); sm += attn[i*n_atoms+j]; }
        for (int j = 0; j < n_atoms; j++) attn[i*n_atoms+j] /= sm;
        for (int d = 0; d < dim; d++) {
            double s = 0;
            for (int j = 0; j < n_atoms; j++) s += (double)attn[i*n_atoms+j] * value[j*dim+d];
            output[i*dim+d] = (float)s;
        }
    }
    free(attn);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_group_action(const float *features, const float *group_element,
                             int n, int dim, float *transformed_features) {
    if (!features || !group_element || !transformed_features || n <= 0 || dim <= 0)
        return FB_STATUS_INVALID_ARG;
    /* Apply group element (dim×dim matrix) to each of n feature vectors */
    for (int i = 0; i < n; i++) {
        for (int d = 0; d < dim; d++) {
            double s = 0.0, kc = 0.0;
            for (int j = 0; j < dim; j++)
                KAHAN_STEP(s, kc, (double)group_element[d*dim+j] * features[i*dim+j]);
            transformed_features[i*dim+d] = (float)s;
        }
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_equivariant_pooling(const float *features, const float *positions,
                                    int n_atoms, int feat_dim, int l_max,
                                    float *pooled_features) {
    if (!features || !pooled_features || n_atoms <= 0 || feat_dim <= 0)
        return FB_STATUS_INVALID_ARG;
    (void)positions; (void)l_max; /* Reference uses simple global sum pooling */
    return fb_permutation_invariant_aggregation(features, n_atoms, feat_dim, pooled_features);
}

FBR_EXPORT fb_status_t fb_covariance_matrix_equivariant(const float *positions, int n_atoms,
                                              float *cov_matrix) {
    if (!positions || !cov_matrix || n_atoms <= 0) return FB_STATUS_INVALID_ARG;
    double com[3] = {0, 0, 0};
    for (int i = 0; i < n_atoms; i++) {
        com[0] += positions[i*3+0];
        com[1] += positions[i*3+1];
        com[2] += positions[i*3+2];
    }
    com[0] /= n_atoms; com[1] /= n_atoms; com[2] /= n_atoms;
    double C[9] = {0};
    for (int i = 0; i < n_atoms; i++) {
        double r[3] = {
            positions[i*3+0] - com[0],
            positions[i*3+1] - com[1],
            positions[i*3+2] - com[2]
        };
        for (int a = 0; a < 3; a++)
            for (int b = 0; b < 3; b++)
                C[a*3+b] += r[a] * r[b];
    }
    for (int i = 0; i < 9; i++) cov_matrix[i] = (float)(C[i] / n_atoms);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 17.12 Radial basis functions
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_radial_basis_functions(const float *distances, int n_distances,
                                       int n_basis, float cutoff, float *rbf) {
    if (!distances || !rbf || n_distances <= 0 || n_basis <= 0 || cutoff <= 0)
        return FB_STATUS_INVALID_ARG;
    /* Gaussian RBFs: phi_k(r) = exp(-((r - c_k)/sigma)^2) */
    float sigma = cutoff / (float)n_basis;
    for (int i = 0; i < n_distances; i++) {
        for (int k = 0; k < n_basis; k++) {
            float c = (k + 0.5f) * sigma;
            float u = (distances[i] - c) / sigma;
            rbf[i*n_basis+k] = expf(-u*u);
        }
    }
    return FB_STATUS_SUCCESS;
}
