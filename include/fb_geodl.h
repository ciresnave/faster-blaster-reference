/**
 * fb_geodl.h — Geometric Deep Learning Reference API (Section 17)
 *
 * Sequential CPU reference for cuEquivariance / e3nn style operations.
 * Implements spherical harmonics, Wigner D-matrices, tensor products,
 * SE(3)-equivariant convolution, and symmetry operations.
 */
#ifndef FB_GEODL_H
#define FB_GEODL_H

#include "fbr_export.h"

#include "fb_rng.h" /* fb_status_t */
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * 17.1 Spherical harmonics & tensor products
 * ========================================================================= */

/**
 * fb_spherical_harmonics — compute Y_l^m(theta, phi) up to l=l_max.
 * @param l_max      maximum angular momentum quantum number
 * @param positions  array of (x,y,z) Cartesian coordinates, length 3*n_points
 * @param n_points   number of points
 * @param Y_lm       output array, length n_points * (l_max+1)^2
 */
FBR_EXPORT fb_status_t fb_spherical_harmonics(int l_max, const float *positions,
                                    int n_points, float *Y_lm);

/**
 * fb_clebsch_gordan_coefficients — compute CG coupling coefficients.
 * @param l1, l2, l3  angular momenta to couple (l3 in |l1-l2|..|l1+l2|)
 * @param cg_coeffs   output array, length (2*l1+1)*(2*l2+1)*(2*l3+1)
 */
FBR_EXPORT fb_status_t fb_clebsch_gordan_coefficients(int l1, int l2, int l3,
                                            float *cg_coeffs);

/**
 * fb_wigner_d_matrix — Wigner D-matrix for SO(3) rotation.
 * @param l        angular momentum quantum number
 * @param alpha, beta, gamma  Euler angles (ZYZ convention)
 * @param D        output, size (2l+1)^2
 */
FBR_EXPORT fb_status_t fb_wigner_d_matrix(int l, float alpha, float beta, float gamma,
                                float *D);

/**
 * fb_irrep_tensor_product — irreducible representation tensor product x1 ⊗ x2.
 * @param x1, x2      input feature vectors (lengths 2*l1+1, 2*l2+1)
 * @param cg_coeffs   pre-computed CG coefficients from fb_clebsch_gordan_coefficients
 * @param result      output, length 2*l3+1
 */
FBR_EXPORT fb_status_t fb_irrep_tensor_product(const float *x1, int l1,
                                     const float *x2, int l2,
                                     const float *cg_coeffs, int l3,
                                     float *result);

/**
 * fb_se3_convolution — SE(3)-equivariant point cloud convolution.
 * @param features_in   input node features, shape n_nodes * in_channels
 * @param positions     node positions, shape n_nodes * 3
 * @param neighbors     neighbor index list, shape n_edges
 * @param edge_attr     edge attributes/relative vectors, shape n_edges * edge_dim
 * @param weights       learnable weights, shape n_edges * in_channels * out_channels
 * @param features_out  output node features, shape n_nodes * out_channels
 */
FBR_EXPORT fb_status_t fb_se3_convolution(int n_nodes, int n_edges, int in_channels,
                                int out_channels, int edge_dim,
                                const float *features_in,
                                const float *positions,
                                const int *neighbors,
                                const float *edge_attr,
                                const float *weights,
                                float *features_out);

/**
 * fb_geometric_message_passing — message passing with geometric edge features.
 */
FBR_EXPORT fb_status_t fb_geometric_message_passing(int n_nodes, int n_edges,
                                          int node_dim, int edge_dim,
                                          const float *node_features,
                                          const int *edge_index,
                                          const float *edge_vectors,
                                          const float *edge_features,
                                          float *output);

/**
 * fb_equivariant_mlp — equivariant MLP on irrep features.
 * @param input       input feature vector
 * @param n_in        input dimension
 * @param weights     weight matrix, shape n_in * n_out
 * @param biases      bias vector, length n_out
 * @param n_out       output dimension
 * @param output      output feature vector
 */
FBR_EXPORT fb_status_t fb_equivariant_mlp(const float *input, int n_in,
                                const float *weights, const float *biases,
                                int n_out, float *output);

/**
 * fb_spherical_to_cartesian — convert spherical harmonics to Cartesian tensor.
 */
FBR_EXPORT fb_status_t fb_spherical_to_cartesian(const float *Y_lm, int l_max,
                                       float *cartesian_tensor);

/* =========================================================================
 * 17.2 Symmetry operations
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_rotate_irreps(const float *features, int l_max, int n_channels,
                              const float *rotation_matrix,
                              float *rotated_features);
FBR_EXPORT fb_status_t fb_rotate_spherical_harmonics(const float *Y_lm, int l,
                                           float alpha, float beta, float gamma,
                                           float *rotated_Y_lm);

FBR_EXPORT fb_status_t fb_center_of_mass(const float *positions, const float *masses,
                               int n_atoms, float *com);
FBR_EXPORT fb_status_t fb_translate_positions(const float *positions, int n_atoms,
                                    const float *translation, float *translated);

FBR_EXPORT fb_status_t fb_reflect_positions(const float *positions, int n_atoms,
                                  const float *plane_normal, float *reflected);
FBR_EXPORT fb_status_t fb_parity_transform(const float *features, const int *parity,
                                 int n, float *reflected_features);

FBR_EXPORT fb_status_t fb_permutation_invariant_aggregation(const float *features,
                                                  int n_atoms, int feat_dim,
                                                  float *aggregated);
FBR_EXPORT fb_status_t fb_permutation_equivariant_attention(const float *query,
                                                  const float *key,
                                                  const float *value,
                                                  int n_atoms, int dim,
                                                  float *output);

FBR_EXPORT fb_status_t fb_group_action(const float *features, const float *group_element,
                             int n, int dim, float *transformed_features);

FBR_EXPORT fb_status_t fb_equivariant_pooling(const float *features, const float *positions,
                                    int n_atoms, int feat_dim, int l_max,
                                    float *pooled_features);

FBR_EXPORT fb_status_t fb_covariance_matrix_equivariant(const float *positions, int n_atoms,
                                              float *cov_matrix);

FBR_EXPORT fb_status_t fb_radial_basis_functions(const float *distances, int n_distances,
                                       int n_basis, float cutoff,
                                       float *rbf);

#ifdef __cplusplus
}
#endif

#endif /* FB_GEODL_H */
