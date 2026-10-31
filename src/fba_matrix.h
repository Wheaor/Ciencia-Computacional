#ifndef FBA_MATRIX_H
#define FBA_MATRIX_H

#include <stdint.h>
#include <stddef.h>

/* Estructura para formato Compressed Sparse Column (CSC) */
typedef struct {
    int32_t rows;          /* M: Número de metabolitos */
    int32_t cols;          /* N: Número de reacciones */
    int32_t nnz;           /* Cantidad de elementos no nulos */
    double  *values;       /* Tamaño: nnz */
    int32_t *row_indices;  /* Tamaño: nnz */
    int32_t *col_pointers; /* Tamaño: cols + 1 */
    size_t  memory_bytes;  /* Huella exacta en RAM */
} CSCMatrix;

/* Estructura para Matriz Densa tradicional (Row-Major contiguo) */
typedef struct {
    int32_t rows;
    int32_t cols;
    double  *data;         /* Tamaño: rows * cols */
    size_t  memory_bytes;  /* Huella exacta en RAM */
} DenseMatrix;

/* Vectores de configuración del problema FBA */
typedef struct {
    int32_t n_reactions;
    double  *lower_bounds;
    double  *upper_bounds;
    double  *objective;
} FBAModelBounds;

/* Prototipos de gestión de memoria y carga */
CSCMatrix* csc_load_from_bins(const char *prefix_path);
DenseMatrix* dense_from_csc(const CSCMatrix *csc);
FBAModelBounds* bounds_load_from_bins(const char *prefix_path, int32_t n_cols);

void csc_free(CSCMatrix *mat);
void dense_free(DenseMatrix *mat);
void bounds_free(FBAModelBounds *b);

/* Operaciones algebraicas de verificación y benchmarking */
double csc_frobenius_norm(const CSCMatrix *csc);
double dense_frobenius_norm(const DenseMatrix *dense);

/* Primitiva central: y = S * x (balance de masa en estado estacionario) */
void csc_matvec(const CSCMatrix *csc, const double *x, double *y);
void dense_matvec(const DenseMatrix *dense, const double *x, double *y);

#endif /* FBA_MATRIX_H */
