#include "fba_matrix.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static void read_bin_or_die(const char *filepath, void *buffer, size_t elem_size, size_t count) {
    FILE *fp = fopen(filepath, "rb");
    if (!fp) {
        fprintf(stderr, "[ERROR] No se pudo abrir el archivo binario: %s\n", filepath);
        exit(EXIT_FAILURE);
    }
    size_t read_count = fread(buffer, elem_size, count, fp);
    fclose(fp);
    if (read_count != count) {
        fprintf(stderr, "[ERROR] Lectura incompleta en %s (esperados %zu, leídos %zu)\n",
                filepath, count, read_count);
        exit(EXIT_FAILURE);
    }
}

CSCMatrix* csc_load_from_bins(const char *prefix_path) {
    char path[512];
    int32_t dims[3] = {0, 0, 0};

    snprintf(path, sizeof(path), "%s_dims.bin", prefix_path);
    read_bin_or_die(path, dims, sizeof(int32_t), 3);

    CSCMatrix *csc = (CSCMatrix*)malloc(sizeof(CSCMatrix));
    if (!csc) exit(EXIT_FAILURE);

    csc->rows = dims[0];
    csc->cols = dims[1];
    csc->nnz  = dims[2];

    size_t val_bytes = (size_t)csc->nnz * sizeof(double);
    size_t row_bytes = (size_t)csc->nnz * sizeof(int32_t);
    size_t col_bytes = (size_t)(csc->cols + 1) * sizeof(int32_t);

    csc->values       = (double*)malloc(val_bytes);
    csc->row_indices  = (int32_t*)malloc(row_bytes);
    csc->col_pointers = (int32_t*)malloc(col_bytes);

    if (!csc->values || !csc->row_indices || !csc->col_pointers) {
        fprintf(stderr, "[ERROR] Fallo de asignación de memoria para CSC.\n");
        exit(EXIT_FAILURE);
    }

    csc->memory_bytes = val_bytes + row_bytes + col_bytes;

    snprintf(path, sizeof(path), "%s_csc_values.bin", prefix_path);
    read_bin_or_die(path, csc->values, sizeof(double), (size_t)csc->nnz);

    snprintf(path, sizeof(path), "%s_csc_row_indices.bin", prefix_path);
    read_bin_or_die(path, csc->row_indices, sizeof(int32_t), (size_t)csc->nnz);

    snprintf(path, sizeof(path), "%s_csc_col_pointers.bin", prefix_path);
    read_bin_or_die(path, csc->col_pointers, sizeof(int32_t), (size_t)(csc->cols + 1));

    return csc;
}

DenseMatrix* dense_from_csc(const CSCMatrix *csc) {
    DenseMatrix *dense = (DenseMatrix*)malloc(sizeof(DenseMatrix));
    if (!dense) exit(EXIT_FAILURE);

    dense->rows = csc->rows;
    dense->cols = csc->cols;
    size_t total_cells = (size_t)csc->rows * (size_t)csc->cols;
    dense->memory_bytes = total_cells * sizeof(double);

    /* calloc inicializa automáticamente las 2.780.937 celdas en 0.0 */
    dense->data = (double*)calloc(total_cells, sizeof(double));
    if (!dense->data) {
        fprintf(stderr, "[ERROR] Fallo de asignación de memoria para Matriz Densa.\n");
        exit(EXIT_FAILURE);
    }

    for (int32_t j = 0; j < csc->cols; ++j) {
        int32_t start = csc->col_pointers[j];
        int32_t end   = csc->col_pointers[j + 1];
        for (int32_t k = start; k < end; ++k) {
            int32_t i = csc->row_indices[k];
            dense->data[(size_t)i * (size_t)csc->cols + (size_t)j] = csc->values[k];
        }
    }
    return dense;
}

FBAModelBounds* bounds_load_from_bins(const char *prefix_path, int32_t n_cols) {
    char path[512];
    FBAModelBounds *b = (FBAModelBounds*)malloc(sizeof(FBAModelBounds));
    if (!b) exit(EXIT_FAILURE);

    b->n_reactions  = n_cols;
    b->lower_bounds = (double*)malloc((size_t)n_cols * sizeof(double));
    b->upper_bounds = (double*)malloc((size_t)n_cols * sizeof(double));
    b->objective    = (double*)malloc((size_t)n_cols * sizeof(double));

    if (!b->lower_bounds || !b->upper_bounds || !b->objective) exit(EXIT_FAILURE);

    snprintf(path, sizeof(path), "%s_lower_bounds.bin", prefix_path);
    read_bin_or_die(path, b->lower_bounds, sizeof(double), (size_t)n_cols);

    snprintf(path, sizeof(path), "%s_upper_bounds.bin", prefix_path);
    read_bin_or_die(path, b->upper_bounds, sizeof(double), (size_t)n_cols);

    snprintf(path, sizeof(path), "%s_objective.bin", prefix_path);
    read_bin_or_die(path, b->objective, sizeof(double), (size_t)n_cols);

    return b;
}

void csc_free(CSCMatrix *mat) {
    if (!mat) return;
    free(mat->values);
    free(mat->row_indices);
    free(mat->col_pointers);
    free(mat);
}

void dense_free(DenseMatrix *mat) {
    if (!mat) return;
    free(mat->data);
    free(mat);
}

void bounds_free(FBAModelBounds *b) {
    if (!b) return;
    free(b->lower_bounds);
    free(b->upper_bounds);
    free(b->objective);
    free(b);
}

double csc_frobenius_norm(const CSCMatrix *csc) {
    double sum = 0.0;
    for (int32_t k = 0; k < csc->nnz; ++k) {
        sum += csc->values[k] * csc->values[k];
    }
    return sqrt(sum);
}

double dense_frobenius_norm(const DenseMatrix *dense) {
    double sum = 0.0;
    size_t total = (size_t)dense->rows * (size_t)dense->cols;
    for (size_t idx = 0; idx < total; ++idx) {
        sum += dense->data[idx] * dense->data[idx];
    }
    return sqrt(sum);
}

void csc_matvec(const CSCMatrix *csc, const double *x, double *y) {
    memset(y, 0, (size_t)csc->rows * sizeof(double));
    for (int32_t j = 0; j < csc->cols; ++j) {
        double x_j = x[j];
        if (x_j == 0.0) continue;
        int32_t start = csc->col_pointers[j];
        int32_t end   = csc->col_pointers[j + 1];
        for (int32_t k = start; k < end; ++k) {
            y[csc->row_indices[k]] += csc->values[k] * x_j;
        }
    }
}

void dense_matvec(const DenseMatrix *dense, const double *x, double *y) {
    int32_t M = dense->rows;
    int32_t N = dense->cols;
    for (int32_t i = 0; i < M; ++i) {
        double acc = 0.0;
        const double *row_ptr = &dense->data[(size_t)i * (size_t)N];
        for (int32_t j = 0; j < N; ++j) {
            acc += row_ptr[j] * x[j];
        }
        y[i] = acc;
    }
}
