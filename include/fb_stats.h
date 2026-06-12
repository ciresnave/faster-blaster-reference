/**
 * fb_stats.h — Data Fitting & Statistics Reference API (Section 14)
 * and Data Analytics & ML Algorithms (Section 15)
 *
 * Sequential CPU reference for oneMKL / AOCL-DA style operations.
 */
#ifndef FB_STATS_H
#define FB_STATS_H

#include "fbr_export.h"

#include "fb_rng.h" /* fb_status_t */
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * Section 14 — Spline handle (opaque struct)
 * ========================================================================= */
typedef struct fb_spline_s fb_spline_t;

/* =========================================================================
 * 14.1 Spline Construction
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_spline_create_1d_linear(const float *x, const float *y, int n, fb_spline_t **handle);
FBR_EXPORT fb_status_t fb_spline_create_1d_quadratic(const float *x, const float *y, int n, int boundary_type,
                                          fb_spline_t **handle);
FBR_EXPORT fb_status_t fb_spline_create_1d_cubic(const float *x, const float *y, int n, int boundary_type, fb_spline_t **handle);
FBR_EXPORT fb_status_t fb_spline_create_1d_hermite(const float *x, const float *y, const float *dy, int n, fb_spline_t **handle);
FBR_EXPORT fb_status_t fb_spline_create_1d_bessel(const float *x, const float *y, int n, fb_spline_t **handle);
FBR_EXPORT fb_status_t fb_spline_create_1d_akima(const float *x, const float *y, int n, fb_spline_t **handle);

FBR_EXPORT fb_status_t fb_spline_create_2d_linear(const float *x, const float *y, const float *z, int nx, int ny,
                                       fb_spline_t **handle);
FBR_EXPORT fb_status_t fb_spline_create_2d_cubic(const float *x, const float *y, const float *z, int nx, int ny, int boundary_type,
                                      fb_spline_t **handle);

/* =========================================================================
 * 14.2 Spline Evaluation
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_spline_eval(const fb_spline_t *handle, const float *query, float *output, int n_queries);
FBR_EXPORT fb_status_t fb_spline_eval_derivative(const fb_spline_t *handle, const float *query, float *output, int order,
                                      int n_queries);
FBR_EXPORT fb_status_t fb_spline_eval_integral(const fb_spline_t *handle, float a, float b, float *result);
FBR_EXPORT fb_status_t fb_spline_eval_batch(const fb_spline_t *handle, const float *query, float *output, int n_queries,
                                 int n_sites);

/* =========================================================================
 * 14.3 Spline Utilities
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_spline_get_coefficients(const fb_spline_t *handle, float *coefficients, int *n);
FBR_EXPORT fb_status_t fb_spline_get_breakpoints(const fb_spline_t *handle, float *breakpoints, int *n);
FBR_EXPORT fb_status_t fb_spline_search_cell(const fb_spline_t *handle, float x, int *cell_index);
FBR_EXPORT fb_status_t fb_spline_destroy(fb_spline_t *handle);

/* =========================================================================
 * 14.4 Summary Statistics
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_stats_mean(const float *data, int n, float *result);
FBR_EXPORT fb_status_t fb_stats_sum(const float *data, int n, float *result);
FBR_EXPORT fb_status_t fb_stats_variance(const float *data, int n, float mean, float *result);
FBR_EXPORT fb_status_t fb_stats_std(const float *data, int n, float mean, float *result);
FBR_EXPORT fb_status_t fb_stats_skewness(const float *data, int n, float mean, float variance, float *result);
FBR_EXPORT fb_status_t fb_stats_kurtosis(const float *data, int n, float mean, float variance, float *result);

FBR_EXPORT fb_status_t fb_stats_raw_moments(const float *data, int n, int max_order, float *moments);
FBR_EXPORT fb_status_t fb_stats_central_moments(const float *data, int n, float mean, int max_order, float *moments);
FBR_EXPORT fb_status_t fb_stats_moments(const float *data, int n, float *moments, int order);

FBR_EXPORT fb_status_t fb_stats_min_max(const float *data, int n, float *min_out, float *max_out);
FBR_EXPORT fb_status_t fb_stats_median(const float *data, int n, float *result);
FBR_EXPORT fb_status_t fb_stats_quantile(const float *data, int n, float q, float *result);
FBR_EXPORT fb_status_t fb_stats_quartiles(const float *data, int n, float *Q1, float *Q2, float *Q3);
FBR_EXPORT fb_status_t fb_stats_percentile(const float *data, int n, float p, float *result);

FBR_EXPORT fb_status_t fb_stats_covariance(const float *x, const float *y, int n, float *result);
FBR_EXPORT fb_status_t fb_stats_covariance_matrix(const float *data, int n_samples, int n_features, float *cov);
FBR_EXPORT fb_status_t fb_stats_correlation(const float *x, const float *y, int n, float *result);
FBR_EXPORT fb_status_t fb_stats_correlation_matrix(const float *data, int n_samples, int n_features, float *corr);

FBR_EXPORT fb_status_t fb_stats_histogram(const float *data, int n, const float *bins, int n_bins, float *histogram);
FBR_EXPORT fb_status_t fb_stats_kde(const float *data, int n, float bandwidth, int kernel_type, const float *eval_points,
                         int n_eval, float *result);

FBR_EXPORT fb_status_t fb_stats_zscore(const float *data, int n, float *output);
FBR_EXPORT fb_status_t fb_stats_modified_zscore(const float *data, int n, float *output);
FBR_EXPORT fb_status_t fb_stats_iqr(const float *data, int n, float *result);
FBR_EXPORT fb_status_t fb_stats_iqr_outliers(const float *data, int n, float iqr_factor, int *outlier_flags);

/* =========================================================================
 * Section 15 — Data Analytics & ML Algorithms
 * ========================================================================= */

/* -------------------------------------------------------------------------
 * 15.1 PCA
 * ------------------------------------------------------------------------- */

typedef struct fb_pca_model_s fb_pca_model_t;

FBR_EXPORT fb_status_t fb_pca_fit(const float *data, int n_samples, int n_features, int n_components, fb_pca_model_t **model);
FBR_EXPORT fb_status_t fb_pca_transform(const float *data, const fb_pca_model_t *model, int n_samples, float *transformed);
FBR_EXPORT fb_status_t fb_pca_fit_transform(const float *data, int n_samples, int n_features, int n_components,
                                 float *transformed);
FBR_EXPORT fb_status_t fb_pca_inverse_transform(const float *transformed, const fb_pca_model_t *model, int n_samples,
                                     float *reconstructed);
FBR_EXPORT fb_status_t fb_pca_explained_variance(const fb_pca_model_t *model, float *variances, int n_components);
FBR_EXPORT fb_status_t fb_pca_destroy(fb_pca_model_t *model);

FBR_EXPORT fb_status_t fb_svd_truncated(const float *A, int m, int n, int k, float *U, float *S, float *Vt);

/* -------------------------------------------------------------------------
 * 15.2 Linear Models
 * ------------------------------------------------------------------------- */

FBR_EXPORT fb_status_t fb_linear_regression_fit(const float *X, const float *y, int n_samples, int n_features, float *coef,
                                     float *intercept);
FBR_EXPORT fb_status_t fb_linear_regression_predict(const float *X, const float *coef, float intercept, int n_samples,
                                         int n_features, float *predictions);
FBR_EXPORT fb_status_t fb_linear_regression_score(const float *X, const float *y, const float *coef, float intercept,
                                       int n_samples, int n_features, float *r_squared);

FBR_EXPORT fb_status_t fb_ridge_regression(const float *X, const float *y, int n, int p, float *beta, float lambda);
FBR_EXPORT fb_status_t fb_lasso_regression(const float *X, const float *y, int n, int p, float *beta, float lambda,
                                int max_iter);
FBR_EXPORT fb_status_t fb_elastic_net_regression(const float *X, const float *y, int n, int p, float *beta,
                                      float lambda1, float lambda2, int max_iter);
FBR_EXPORT fb_status_t fb_ridge_regression_fit(const float *X, const float *y, int n_samples, int n_features, float alpha,
                                    float *coef, float *intercept);
FBR_EXPORT fb_status_t fb_lasso_regression_fit(const float *X, const float *y, int n_samples, int n_features, float alpha,
                                    float *coef, float *intercept);
FBR_EXPORT fb_status_t fb_elastic_net_fit(const float *X, const float *y, int n_samples, int n_features, float alpha,
                               float l1_ratio, float *coef, float *intercept);

FBR_EXPORT fb_status_t fb_logistic_regression(const float *X, const float *y, int n, int p, float *beta,
                                   float lambda, int max_iter);
FBR_EXPORT fb_status_t fb_logistic_regression_fit(const float *X, const float *y, int n_samples, int n_features, int max_iter,
                                       float *coef, float *intercept);
FBR_EXPORT fb_status_t fb_logistic_regression_predict(const float *X, const float *coef, float intercept, int n_samples,
                                           int n_features, int *predictions);
FBR_EXPORT fb_status_t fb_logistic_regression_predict_proba(const float *X, const float *coef, float intercept, int n_samples,
                                                 int n_features, float *probabilities);

/* -------------------------------------------------------------------------
 * 15.3 Clustering
 * ------------------------------------------------------------------------- */

FBR_EXPORT fb_status_t fb_kmeans_fit(const float *data, int n_samples, int n_features, int k, int max_iter, float *centroids,
                          int *labels);
FBR_EXPORT fb_status_t fb_kmeans_predict(const float *data, const float *centroids, int k, int n_features, int n_samples,
                              int *labels);
FBR_EXPORT fb_status_t fb_kmeans_inertia(const float *data, const float *centroids, const int *labels, int n_samples,
                              int n_features, int k, float *inertia);

FBR_EXPORT fb_status_t fb_dbscan(const float *X, int n, int d, float eps2, int min_pts, int *labels);
FBR_EXPORT fb_status_t fb_dbscan_fit(const float *data, int n_samples, int n_features, float eps, int min_samples, int *labels,
                          int *n_clusters);

FBR_EXPORT fb_status_t fb_hierarchical_clustering(const float *X, int n, int d, int *labels, int n_clusters);
FBR_EXPORT fb_status_t fb_hierarchical_fit(const float *data, int n_samples, int n_features, int linkage_type,
                                float *distance_matrix);
FBR_EXPORT fb_status_t fb_hierarchical_cut(const float *distance_matrix, int n_samples, int n_clusters, int *labels);

FBR_EXPORT fb_status_t fb_agglomerative_clustering(const float *X, int n, int d, int *labels, int n_clusters);
FBR_EXPORT fb_status_t fb_agglomerative_fit(const float *data, int n_samples, int n_features, int n_clusters, int linkage,
                                 int *labels);

/* -------------------------------------------------------------------------
 * 15.4 Decision Trees
 * ------------------------------------------------------------------------- */

typedef struct fb_tree_model_s fb_tree_model_t;

FBR_EXPORT fb_status_t fb_decision_tree_fit(const float *X, const float *y, int n_samples, int n_features, int max_depth,
                                 int min_samples_split, fb_tree_model_t **model);
FBR_EXPORT fb_status_t fb_decision_tree_predict(const float *X, const fb_tree_model_t *model, int n_samples, int n_features,
                                     float *predictions);
FBR_EXPORT fb_status_t fb_decision_tree_feature_importance(const fb_tree_model_t *model, float *importances, int n_features);
FBR_EXPORT fb_status_t fb_decision_tree_destroy(fb_tree_model_t *model);

/* -------------------------------------------------------------------------
 * 15.5 Preprocessing
 * ------------------------------------------------------------------------- */

FBR_EXPORT fb_status_t fb_standardize(const float *data, int n, float *output);
FBR_EXPORT fb_status_t fb_normalize(const float *data, int n, int norm_type, float *output);
FBR_EXPORT fb_status_t fb_min_max_scale(const float *data, int n, float min_val, float max_val, float *output);

FBR_EXPORT fb_status_t fb_normalize_unified(int n, const float *input, float *output, int norm_type, int mode, float eps,
                                 const float *gamma, const float *beta_norm, int num_groups);

FBR_EXPORT fb_status_t fb_impute_mean(const float *data, const int *mask, int n_samples, int n_features, float *imputed);
FBR_EXPORT fb_status_t fb_impute_median(const float *data, const int *mask, int n_samples, int n_features, float *imputed);
FBR_EXPORT fb_status_t fb_impute_knn(const float *data, const int *mask, int n_samples, int n_features, int k, float *imputed);

FBR_EXPORT fb_status_t fb_feature_variance_threshold(const float *data, int n_samples, int n_features, float threshold,
                                          int *selected_indices, int *n_selected);
FBR_EXPORT fb_status_t fb_feature_univariate_selection(const float *X, const float *y, int n_samples, int n_features, int k_best,
                                            int *selected_indices, float *scores);
FBR_EXPORT fb_status_t fb_feature_recursive_elimination(const float *X, const float *y, int n_samples, int n_features,
                                             int n_to_select, int *selected_indices);

FBR_EXPORT fb_status_t fb_train_test_split(const float *data, const float *labels, int n_samples, float test_size, int shuffle,
                                float *train_data, float *test_data, float *train_labels, float *test_labels,
                                int *n_train, int *n_test);
FBR_EXPORT fb_status_t fb_kfold_split(const float *data, int n_samples, int n_folds, int *fold_indices);

/* =========================================================================
 * Phase 8.8 — Data Fitting: B-spline, Polynomial Spline, Multi-derivative
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_bspline_eval(int degree, const float *knots, const float *ctrl,
                            int n_ctrl, float t, float *result);
FBR_EXPORT fb_status_t fb_spline_eval_kth_derivative(const fb_spline_t *handle,
                                          float x, int k, float *result);
FBR_EXPORT fb_status_t fb_spline_eval_parametric(fb_spline_t * const *splines, int n_dim,
                                      float t, float *result);
FBR_EXPORT fb_status_t fb_polynomial_spline_fit(const float *x, const float *y, int n,
                                     int degree, float *coef);
FBR_EXPORT fb_status_t fb_polynomial_spline_eval(const float *coef, int degree,
                                      float x, float *result);

/* =========================================================================
 * Phase 8.9 — Data Analytics & ML
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_silhouette_score(const float *data, const int *labels,
                                int n_samples, int n_features, float *score);
FBR_EXPORT fb_status_t fb_sgd_linear_fit(const float *X, const float *y,
                               int n_samples, int n_features,
                               int max_iter, float lr, int batch_size,
                               float *coef, float *intercept);
FBR_EXPORT fb_status_t fb_pca_incremental_fit(const float *data, int n_samples, int n_features,
                                   int n_components, int batch_size, fb_pca_model_t **model);
FBR_EXPORT fb_status_t fb_pca_kernel_fit(const float *data, int n_samples, int n_features,
                               int n_components, float gamma, fb_pca_model_t **model);
FBR_EXPORT fb_status_t fb_gmm_fit(const float *data, int n_samples, int n_features,
                        int n_components, int max_iter, float tol,
                        float *weights, float *means, float *variances);
FBR_EXPORT fb_status_t fb_spectral_clustering_fit(const float *data, int n_samples,
                                       int n_features, int n_clusters, float sigma,
                                       int max_iter, int *labels);
FBR_EXPORT fb_status_t fb_random_forest_fit(const float *X, const float *y,
                                 int n_samples, int n_features, int n_trees,
                                 int max_depth, fb_tree_model_t **model);
FBR_EXPORT fb_status_t fb_gradient_boosting_fit(const float *X, const float *y,
                                     int n_samples, int n_features,
                                     int n_estimators, float learning_rate,
                                     int max_depth, fb_tree_model_t **model);
FBR_EXPORT fb_status_t fb_decision_tree_prune(fb_tree_model_t *model,
                                   const float *X_val, const float *y_val,
                                   int n_val, float ccp_alpha);

#ifdef __cplusplus
}
#endif

#endif /* FB_STATS_H */
