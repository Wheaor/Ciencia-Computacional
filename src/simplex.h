#ifndef SIMPLEX_H
#define SIMPLEX_H

#include "fba_matrix.h"
#include <stdint.h>

typedef enum {
    SIMPLEX_OPTIMAL = 0,
    SIMPLEX_UNBOUNDED = 1,
    SIMPLEX_MAX_ITER = 2,
    SIMPLEX_INFEASIBLE = 3
} SimplexStatus;

typedef struct {
    SimplexStatus status;
    int32_t       phase1_iterations;
    int32_t       phase2_iterations;
    int32_t       total_iterations;
    double        objective_value;
    double        solve_time_ms;
    double        pricing_time_ms;
    double        *fluxes;              /* Vector solución v (tamaño N) */
    double        max_residual;         /* Error estequiométrico máx ||S*v||_inf */
    double        max_bound_violation;  /* Violación máxima de cotas LB <= v <= UB */
} SimplexResult;

SimplexResult* simplex_solve_csc(const CSCMatrix *S, const FBAModelBounds *bounds, int32_t max_iter);
SimplexResult* simplex_solve_dense(const DenseMatrix *S, const FBAModelBounds *bounds, int32_t max_iter);
void simplex_result_free(SimplexResult *res);

#endif /* SIMPLEX_H */
