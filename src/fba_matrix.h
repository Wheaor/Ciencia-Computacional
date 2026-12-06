#ifndef FBA_MATRIX_H
#define FBA_MATRIX_H

#include <stdint.h>
#include <stddef.h>

typedef struct {
    int32_t rows;
    int32_t cols;
    int32_t nnz;
    double  *values;
    int32_t *row_indices;
    int32_t *col_pointers;
    size_t  memory_bytes;
} CSCMatrix;

typedef struct {
    int32_t rows;
    int32_t cols;
    double  *data;
    size_t  memory_bytes;
} DenseMatrix;

typedef struct {
    int32_t n_reactions;
    double  *lower_bounds;
    double  *upper_bounds;
    double  *objective;
} FBAModelBounds;

CSCMatrix* csc_load_from_bins(const char *prefix_path);
DenseMatrix* dense_from_csc(const CSCMatrix *csc);
FBAModelBounds* bounds_load_from_bins(const char *prefix_path, int32_t n_cols);

void csc_free(CSCMatrix *mat);
void dense_free(DenseMatrix *mat);
void bounds_free(FBAModelBounds *b);

double csc_frobenius_norm(const CSCMatrix *csc);
double dense_frobenius_norm(const DenseMatrix *dense);

void csc_matvec(const CSCMatrix *csc, const double *x, double *y);
void dense_matvec(const DenseMatrix *dense, const double *x, double *y);

#endif
