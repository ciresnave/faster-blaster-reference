/* dlarrv - Compute eigenvectors using RRR method
 * Computes eigenvectors of symmetric tridiagonal using relatively robust
 * representations */
#include <blas_reference.h>
#include <stdlib.h>
#include <string.h>

static double fb_dlarrv_abs(double value) {
    return (value < 0.0) ? -value : value;
}

static double fb_dlarrv_max(double left, double right) {
    return (left > right) ? left : right;
}

static int fb_dlarrv_max_int(int left, int right) {
    return (left > right) ? left : right;
}

static void fb_dlarrv_build_block_matrix(int block_size, const double *d, const double *l, double *matrix) {
    memset(matrix, 0, (size_t)block_size * (size_t)block_size * sizeof(double));

    for (int row = 0; row < block_size; ++row) {
        matrix[(size_t)row * (size_t)block_size + (size_t)row] = d[row];
        if (row > 0) {
            matrix[(size_t)row * (size_t)block_size + (size_t)row] += l[row - 1] * l[row - 1] * d[row - 1];
        }
    }
    for (int row = 0; row < block_size - 1; ++row) {
        const double offdiag = l[row] * d[row];

        matrix[(size_t)row * (size_t)block_size + (size_t)(row + 1)] = offdiag;
        matrix[(size_t)(row + 1) * (size_t)block_size + (size_t)row] = offdiag;
    }
}

static void fb_dlarrv_swap_columns(int n, double *vectors, int left, int right) {
    for (int row = 0; row < n; ++row) {
        const size_t left_index = (size_t)row * (size_t)n + (size_t)left;
        const size_t right_index = (size_t)row * (size_t)n + (size_t)right;
        const double temp = vectors[left_index];

        vectors[left_index] = vectors[right_index];
        vectors[right_index] = temp;
    }
}

static void fb_dlarrv_sort_pairs(int n, double *eigenvalues, double *vectors) {
    for (int left = 0; left < n - 1; ++left) {
        int best = left;

        for (int right = left + 1; right < n; ++right) {
            if (eigenvalues[right] < eigenvalues[best]) {
                best = right;
            }
        }
        if (best != left) {
            const double temp = eigenvalues[left];

            eigenvalues[left] = eigenvalues[best];
            eigenvalues[best] = temp;
            fb_dlarrv_swap_columns(n, vectors, left, best);
        }
    }
}

static void fb_dlarrv_normalize_pairs(int n, double *vectors) {
    for (int column = 0; column < n; ++column) {
        double norm_sq = 0.0;
        int max_row = 0;
        double max_abs = 0.0;

        for (int row = 0; row < n; ++row) {
            const double value = vectors[(size_t)row * (size_t)n + (size_t)column];
            const double value_abs = fb_dlarrv_abs(value);

            norm_sq += value * value;
            if (value_abs > max_abs) {
                max_abs = value_abs;
                max_row = row;
            }
        }
        if (norm_sq > 0.0) {
            const double scale = 1.0 / sqrt(norm_sq);

            for (int row = 0; row < n; ++row) {
                vectors[(size_t)row * (size_t)n + (size_t)column] *= scale;
            }
        }
        if (vectors[(size_t)max_row * (size_t)n + (size_t)column] < 0.0) {
            for (int row = 0; row < n; ++row) {
                vectors[(size_t)row * (size_t)n + (size_t)column] = -vectors[(size_t)row * (size_t)n + (size_t)column];
            }
        }
    }
}

static int fb_dlarrv_jacobi(int n, double *matrix, double *eigenvalues, double *vectors) {
    const double eps = 2.2204460492503131e-16;
    double norm = 0.0;
    int max_iterations = fb_dlarrv_max_int(32, 64 * n * n);

    memset(vectors, 0, (size_t)n * (size_t)n * sizeof(double));
    for (int index = 0; index < n; ++index) {
        vectors[(size_t)index * (size_t)n + (size_t)index] = 1.0;
    }
    if (n == 1) {
        eigenvalues[0] = matrix[0];
        return 0;
    }

    for (int row = 0; row < n; ++row) {
        for (int column = 0; column < n; ++column) {
            norm = fb_dlarrv_max(norm, fb_dlarrv_abs(matrix[(size_t)row * (size_t)n + (size_t)column]));
        }
    }
    if (norm == 0.0) {
        for (int index = 0; index < n; ++index) {
            eigenvalues[index] = 0.0;
        }
        return 0;
    }

    for (int iter = 0; iter < max_iterations; ++iter) {
        double max_offdiag = 0.0;
        int pivot_row = 0;
        int pivot_col = 1;

        for (int row = 0; row < n - 1; ++row) {
            for (int column = row + 1; column < n; ++column) {
                const double value = fb_dlarrv_abs(matrix[(size_t)row * (size_t)n + (size_t)column]);

                if (value > max_offdiag) {
                    max_offdiag = value;
                    pivot_row = row;
                    pivot_col = column;
                }
            }
        }
        if (max_offdiag <= 64.0 * eps * norm) {
            break;
        }

        {
            const size_t pp = (size_t)pivot_row * (size_t)n + (size_t)pivot_row;
            const size_t qq = (size_t)pivot_col * (size_t)n + (size_t)pivot_col;
            const size_t pq = (size_t)pivot_row * (size_t)n + (size_t)pivot_col;
            const double app = matrix[pp];
            const double aqq = matrix[qq];
            const double apq = matrix[pq];
            const double tau = (aqq - app) / (2.0 * apq);
            const double sign = (tau >= 0.0) ? 1.0 : -1.0;
            const double t = sign / (fb_dlarrv_abs(tau) + sqrt(1.0 + tau * tau));
            const double c = 1.0 / sqrt(1.0 + t * t);
            const double s = t * c;

            for (int row = 0; row < n; ++row) {
                if (row != pivot_row && row != pivot_col) {
                    const size_t row_p = (size_t)row * (size_t)n + (size_t)pivot_row;
                    const size_t row_q = (size_t)row * (size_t)n + (size_t)pivot_col;
                    const double arp = matrix[row_p];
                    const double arq = matrix[row_q];
                    const double new_arp = c * arp - s * arq;
                    const double new_arq = s * arp + c * arq;

                    matrix[row_p] = new_arp;
                    matrix[(size_t)pivot_row * (size_t)n + (size_t)row] = new_arp;
                    matrix[row_q] = new_arq;
                    matrix[(size_t)pivot_col * (size_t)n + (size_t)row] = new_arq;
                }
            }

            matrix[pp] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
            matrix[qq] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
            matrix[pq] = 0.0;
            matrix[(size_t)pivot_col * (size_t)n + (size_t)pivot_row] = 0.0;

            for (int row = 0; row < n; ++row) {
                const size_t row_p = (size_t)row * (size_t)n + (size_t)pivot_row;
                const size_t row_q = (size_t)row * (size_t)n + (size_t)pivot_col;
                const double vrp = vectors[row_p];
                const double vrq = vectors[row_q];

                vectors[row_p] = c * vrp - s * vrq;
                vectors[row_q] = s * vrp + c * vrq;
            }
        }
    }

    for (int index = 0; index < n; ++index) {
        eigenvalues[index] = matrix[(size_t)index * (size_t)n + (size_t)index];
    }
    fb_dlarrv_sort_pairs(n, eigenvalues, vectors);
    fb_dlarrv_normalize_pairs(n, vectors);
    return 0;
}
LAPACK_AUX FBR_EXPORT void dlarrv_(int *n, double *vl, double *vu, double *d, double *l,
                           double *pivmin, int *isplit, int *m, int *dol,
                           int *dou, double *minrgp, double *rtol1,
                           double *rtol2, double *w, double *werr, double *wgap,
                           int *iblock, int *indexw, double *gers, double *z,
                           int *ldz, int *isuppz, double *work, int *iwork,
                           int *info) {
  int nn = *n;
  int mm = *m;
  int ldz_val = *ldz;
  int do_low = *dol - 1;
  int do_high = *dou - 1;
  double pmin = fb_dlarrv_abs(*pivmin);
  int *block_starts = NULL;
  int *block_sizes = NULL;
  double *matrix = NULL;
  double *eigenvectors = NULL;
  double *eigenvalues = NULL;
  int block_count = 0;
  int max_block_size = 0;

  (void)vl;
  (void)vu;
  (void)gers;
  (void)minrgp;
  (void)rtol1;
  (void)rtol2;

  *info = 0;
  if (nn < 0) {
      *info = -1;
      return;
  }
  if (mm < 0 || mm > nn) {
      *info = -8;
      return;
  }
  if (nn == 0 || mm == 0) {
      return;
  }
  if (ldz_val < nn) {
      *info = -21;
      return;
  }
  if (*dol < 1 || *dol > mm) {
      *info = -9;
      return;
  }
  if (*dou < *dol || *dou > mm) {
      *info = -10;
      return;
  }
  if (pmin == 0.0) {
      pmin = 1.0e-12;
  }

  if (z) {
      memset(z, 0, (size_t)ldz_val * (size_t)fb_dlarrv_max_int(mm, 1) * sizeof(double));
  }
  if (isuppz) {
      memset(isuppz, 0, (size_t)(2 * fb_dlarrv_max_int(mm, 1)) * sizeof(int));
  }

  block_starts = (int *)malloc((size_t)nn * sizeof(int));
  block_sizes = (int *)malloc((size_t)nn * sizeof(int));
  if (block_starts == NULL || block_sizes == NULL) {
      *info = -1;
      goto cleanup;
  }

  for (int start = 0; start < nn;) {
      int end = nn - 1;

      if (isplit != NULL) {
          end = isplit[block_count] - 1;
          if (end < start || end >= nn) {
              end = nn - 1;
          }
      }
      block_starts[block_count] = start;
      block_sizes[block_count] = end - start + 1;
      if (block_sizes[block_count] <= 0) {
          *info = -1;
          goto cleanup;
      }
      if (block_sizes[block_count] > max_block_size) {
          max_block_size = block_sizes[block_count];
      }
      ++block_count;
      start = end + 1;
  }

  matrix = (double *)malloc((size_t)max_block_size * (size_t)max_block_size * sizeof(double));
  eigenvectors = (double *)malloc((size_t)max_block_size * (size_t)max_block_size * sizeof(double));
  eigenvalues = (double *)malloc((size_t)max_block_size * sizeof(double));
  if (matrix == NULL || eigenvectors == NULL || eigenvalues == NULL) {
      *info = -1;
      goto cleanup;
  }

  for (int block = 0; block < block_count; ++block) {
      const int block_start = block_starts[block];
      const int block_size = block_sizes[block];
      int needs_block = 0;

      for (int j = do_low; j <= do_high; ++j) {
          int block_id = 1;

          if (iblock != NULL && iblock[j] > 0 && iblock[j] <= block_count) {
              block_id = iblock[j];
          }
          if (block_id == block + 1) {
              needs_block = 1;
              break;
          }
      }
      if (!needs_block) {
          continue;
      }

      fb_dlarrv_build_block_matrix(block_size, &d[block_start], &l[block_start], matrix);
      if (fb_dlarrv_jacobi(block_size, matrix, eigenvalues, eigenvectors) != 0) {
          *info = 5;
          goto cleanup;
      }

      for (int j = do_low; j <= do_high; ++j) {
          int block_id = 1;
          int local_index;
          double max_component = 0.0;
          double support_tol;
          int first_support = 0;
          int last_support = block_size - 1;

          if (iblock != NULL && iblock[j] > 0 && iblock[j] <= block_count) {
              block_id = iblock[j];
          }
          if (block_id != block + 1) {
              continue;
          }

          local_index = (indexw != NULL) ? (indexw[j] - 1) : j;
          if (local_index < 0) {
              local_index = 0;
          }
          if (local_index >= block_size) {
              local_index = block_size - 1;
          }

          if (iblock != NULL && iblock[j] <= 0) {
              iblock[j] = block + 1;
          }
          if (w != NULL) {
              w[j] = eigenvalues[local_index];
          }
          if (werr != NULL) {
              werr[j] = 0.0;
          }
          for (int row = 0; row < block_size; ++row) {
              const double value = eigenvectors[(size_t)row * (size_t)block_size + (size_t)local_index];

              z[(size_t)(block_start + row) + (size_t)j * (size_t)ldz_val] = value;
              if (fb_dlarrv_abs(value) > max_component) {
                  max_component = fb_dlarrv_abs(value);
              }
          }

          support_tol = fb_dlarrv_max(1.0e-12, 32.0 * 2.2204460492503131e-16 * max_component);
          for (int row = 0; row < block_size; ++row) {
              if (fb_dlarrv_abs(eigenvectors[(size_t)row * (size_t)block_size + (size_t)local_index]) > support_tol) {
                  first_support = row;
                  break;
              }
          }
          for (int row = block_size - 1; row >= first_support; --row) {
              if (fb_dlarrv_abs(eigenvectors[(size_t)row * (size_t)block_size + (size_t)local_index]) > support_tol) {
                  last_support = row;
                  break;
              }
          }
          if (isuppz != NULL) {
              isuppz[2 * j] = block_start + first_support + 1;
              isuppz[2 * j + 1] = block_start + last_support + 1;
          }
          if (work != NULL) {
              work[j] = (w != NULL) ? w[j] : 0.0;
          }
          if (iwork != NULL) {
              iwork[j] = block_start + local_index + 1;
          }
      }
  }

  if (wgap != NULL) {
      for (int j = do_low; j <= do_high; ++j) {
          double gap = pmin;

          if (j < mm - 1) {
              gap = fb_dlarrv_abs(w[j + 1] - w[j]);
          } else if (j > 0) {
              gap = fb_dlarrv_abs(w[j] - w[j - 1]);
          }
          if (gap < pmin) {
              gap = pmin;
          }
          wgap[j] = gap;
      }
  }

cleanup:
    free(eigenvalues);
    free(eigenvectors);
    free(matrix);
    free(block_sizes);
    free(block_starts);
}
