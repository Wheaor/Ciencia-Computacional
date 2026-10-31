#define _POSIX_C_SOURCE 199309L
#include "simplex.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define EPS_PIVOT   1e-9
#define EPS_OPT     1e-7
#define EPS_FEAS    1e-7

static double elapsed_ms(struct timespec a, struct timespec b) {
    return (double)(b.tv_sec - a.tv_sec) * 1000.0 +
           (double)(b.tv_nsec - a.tv_nsec) / 1000000.0;
}

typedef enum {
    VAR_AT_LB = 0,
    VAR_AT_UB = 1,
    VAR_BASIC = 2
} VarState;

static SimplexResult* revised_simplex_two_phase(
    const CSCMatrix *csc,
    const DenseMatrix *dense,
    const FBAModelBounds *bounds,
    int32_t max_iter
) {
    struct timespec t_start, t_end, tp0, tp1;
    clock_gettime(CLOCK_MONOTONIC, &t_start);

    const int32_t M = (csc != NULL) ? csc->rows : dense->rows;
    const int32_t N = (csc != NULL) ? csc->cols : dense->cols;

    /*
     * Descomposición general con desplazamiento a cotas factibles:
     * Para toda reacción j:
     *   - Si lb_j >= 0: v_j >= lb_j >= 0
     *   - Si ub_j <= 0: v_j <= ub_j <= 0
     *   - Si lb_j < 0 < ub_j: se descompone en v_j = v_j^+ - v_j^-
     *     con v_j^+ in [0, ub_j] y v_j^- in [0, -lb_j].
     * De este modo todas las variables estructurales tienen cotas reales [lb, ub]
     * y podemos inicializarlas dentro de su dominio válido.
     */
    const int32_t N2 = 2 * N;
    const int32_t VARS = N2 + M;

    double *lb    = (double*)calloc((size_t)VARS, sizeof(double));
    double *ub    = (double*)calloc((size_t)VARS, sizeof(double));
    double *obj   = (double*)calloc((size_t)VARS, sizeof(double));
    double *x     = (double*)calloc((size_t)VARS, sizeof(double));
    VarState *state = (VarState*)malloc((size_t)VARS * sizeof(VarState));

    int32_t *basis    = (int32_t*)malloc((size_t)M * sizeof(int32_t));
    double  *art_sign = (double*)malloc((size_t)M * sizeof(double));
    double  *B_inv    = (double*)calloc((size_t)M * (size_t)M, sizeof(double));
    double  *pi       = (double*)calloc((size_t)M, sizeof(double));
    double  *d_col    = (double*)calloc((size_t)M, sizeof(double));
    double  *col_aq   = (double*)calloc((size_t)M, sizeof(double));
    double  *v_init   = (double*)calloc((size_t)N, sizeof(double));
    double  *sv_init  = (double*)calloc((size_t)M, sizeof(double));

    if (!lb || !ub || !x || !obj || !state || !basis || !art_sign ||
        !B_inv || !pi || !d_col || !col_aq || !v_init || !sv_init) {
        fprintf(stderr, "[ERROR] Fallo de memoria en Simplex de Dos Fases.\n");
        exit(EXIT_FAILURE);
    }

    /* 1. Configurar variables estructurales respetando lb_j > 0 o ub_j < 0 */
    for (int32_t j = 0; j < N; ++j) {
        double l = bounds->lower_bounds[j];
        double u = bounds->upper_bounds[j];

        if (l >= 0.0) {
            lb[j] = l;
            ub[j] = u;
            x[j]  = l;
            state[j] = VAR_AT_LB;

            lb[N + j] = 0.0;
            ub[N + j] = 0.0;
            x[N + j]  = 0.0;
            state[N + j] = VAR_AT_LB;
        } else if (u <= 0.0) {
            lb[j] = 0.0;
            ub[j] = 0.0;
            x[j]  = 0.0;
            state[j] = VAR_AT_LB;

            lb[N + j] = -u;
            ub[N + j] = -l;
            x[N + j]  = -u;
            state[N + j] = VAR_AT_LB;
        } else {
            /* l < 0 < u */
            lb[j] = 0.0;
            ub[j] = u;
            x[j]  = 0.0;
            state[j] = VAR_AT_LB;

            lb[N + j] = 0.0;
            ub[N + j] = -l;
            x[N + j]  = 0.0;
            state[N + j] = VAR_AT_LB;
        }
        v_init[j] = x[j] - x[N + j];
    }

    /* 2. Calcular desbalance inicial S * v_init para configurar Fase I */
    if (csc != NULL) {
        csc_matvec(csc, v_init, sv_init);
    } else {
        dense_matvec(dense, v_init, sv_init);
    }

    double initial_infeasibility = 0.0;
    for (int32_t i = 0; i < M; ++i) {
        int32_t art_idx = N2 + i;
        double rhs_i = -sv_init[i]; /* Queremos S*v + s_i * a_i = 0 => s_i * a_i = - (S*v_init)_i */
        if (rhs_i >= 0.0) {
            art_sign[i] = 1.0;
            x[art_idx]  = rhs_i;
        } else {
            art_sign[i] = -1.0;
            x[art_idx]  = -rhs_i;
        }
        initial_infeasibility += x[art_idx];

        lb[art_idx] = 0.0;
        ub[art_idx] = (x[art_idx] > EPS_FEAS) ? 1e12 : 0.0;
        state[art_idx] = VAR_BASIC;
        basis[i] = art_idx;
        B_inv[(size_t)i * (size_t)M + (size_t)i] = art_sign[i];
    }

    int phase = (initial_infeasibility > EPS_FEAS) ? 1 : 2;
    int32_t p1_iters = 0;
    int32_t p2_iters = 0;
    double pricing_accum_ms = 0.0;
    SimplexStatus status = SIMPLEX_MAX_ITER;

    /* Configurar vector objetivo según la fase inicial */
    if (phase == 1) {
        memset(obj, 0, (size_t)VARS * sizeof(double));
        for (int32_t i = 0; i < M; ++i) {
            if (ub[N2 + i] > 0.0) {
                obj[N2 + i] = -1.0; /* Minimizar la suma de artificiales <=> Maximizar -sum(a_i) */
            }
        }
    } else {
        for (int32_t j = 0; j < N; ++j) {
            obj[j]     = bounds->objective[j];
            obj[N + j] = -bounds->objective[j];
        }
    }

    int32_t total_iter = 0;
    while (total_iter < max_iter) {
        /* PASO 1: Calcular multiplicadores pi^T = c_B^T * B^-1 */
        memset(pi, 0, (size_t)M * sizeof(double));
        for (int32_t r = 0; r < M; ++r) {
            double cb_r = obj[basis[r]];
            if (fabs(cb_r) > 1e-15) {
                const double *binv_row = &B_inv[(size_t)r * (size_t)M];
                for (int32_t c = 0; c < M; ++c) {
                    pi[c] += cb_r * binv_row[c];
                }
            }
        }

        /* PASO 2: PRICING (Selección de variable entrante q) */
        clock_gettime(CLOCK_MONOTONIC, &tp0);
        int32_t entering_q = -1;
        double best_rc = EPS_OPT;

        if (csc != NULL) {
            for (int32_t j = 0; j < N; ++j) {
                double dot = 0.0;
                int32_t start = csc->col_pointers[j];
                int32_t end   = csc->col_pointers[j + 1];
                for (int32_t k = start; k < end; ++k) {
                    dot += pi[csc->row_indices[k]] * csc->values[k];
                }

                if (state[j] != VAR_BASIC && (ub[j] - lb[j] > EPS_FEAS)) {
                    double rc_pos = obj[j] - dot;
                    if (state[j] == VAR_AT_LB && rc_pos > best_rc) {
                        best_rc = rc_pos;
                        entering_q = j;
                    } else if (state[j] == VAR_AT_UB && -rc_pos > best_rc) {
                        best_rc = -rc_pos;
                        entering_q = j;
                    }
                }

                int32_t j_neg = N + j;
                if (state[j_neg] != VAR_BASIC && (ub[j_neg] - lb[j_neg] > EPS_FEAS)) {
                    double rc_neg = obj[j_neg] + dot;
                    if (state[j_neg] == VAR_AT_LB && rc_neg > best_rc) {
                        best_rc = rc_neg;
                        entering_q = j_neg;
                    } else if (state[j_neg] == VAR_AT_UB && -rc_neg > best_rc) {
                        best_rc = -rc_neg;
                        entering_q = j_neg;
                    }
                }
            }
        } else {
            for (int32_t j = 0; j < N; ++j) {
                double dot = 0.0;
                for (int32_t i = 0; i < M; ++i) {
                    dot += pi[i] * dense->data[(size_t)i * (size_t)N + (size_t)j];
                }

                if (state[j] != VAR_BASIC && (ub[j] - lb[j] > EPS_FEAS)) {
                    double rc_pos = obj[j] - dot;
                    if (state[j] == VAR_AT_LB && rc_pos > best_rc) {
                        best_rc = rc_pos;
                        entering_q = j;
                    } else if (state[j] == VAR_AT_UB && -rc_pos > best_rc) {
                        best_rc = -rc_pos;
                        entering_q = j;
                    }
                }

                int32_t j_neg = N + j;
                if (state[j_neg] != VAR_BASIC && (ub[j_neg] - lb[j_neg] > EPS_FEAS)) {
                    double rc_neg = obj[j_neg] + dot;
                    if (state[j_neg] == VAR_AT_LB && rc_neg > best_rc) {
                        best_rc = rc_neg;
                        entering_q = j_neg;
                    } else if (state[j_neg] == VAR_AT_UB && -rc_neg > best_rc) {
                        best_rc = -rc_neg;
                        entering_q = j_neg;
                    }
                }
            }
        }
        clock_gettime(CLOCK_MONOTONIC, &tp1);
        pricing_accum_ms += elapsed_ms(tp0, tp1);

        /* Verificar si no hay más columnas mejorables en la fase actual */
        if (entering_q == -1) {
            if (phase == 1) {
                double art_sum = 0.0;
                for (int32_t i = 0; i < M; ++i) {
                    art_sum += x[N2 + i];
                }
                if (art_sum > 1e-5) {
                    status = SIMPLEX_INFEASIBLE;
                    break;
                }
                /* Transición limpia de Fase I a Fase II */
                for (int32_t i = 0; i < M; ++i) {
                    x[N2 + i]   = 0.0;
                    ub[N2 + i]  = 0.0;
                    obj[N2 + i] = 0.0;
                }
                for (int32_t j = 0; j < N; ++j) {
                    obj[j]     = bounds->objective[j];
                    obj[N + j] = -bounds->objective[j];
                }
                phase = 2;
                continue;
            } else {
                status = SIMPLEX_OPTIMAL;
                break;
            }
        }

        /* PASO 3: FTRAN (d = B^-1 * A_q) */
        int32_t orig_col = (entering_q < N) ? entering_q : (entering_q - N);
        double sign_col  = (entering_q < N) ? 1.0 : -1.0;
        double move_dir  = (state[entering_q] == VAR_AT_LB) ? 1.0 : -1.0;

        memset(d_col, 0, (size_t)M * sizeof(double));
        if (csc != NULL) {
            int32_t start = csc->col_pointers[orig_col];
            int32_t end   = csc->col_pointers[orig_col + 1];
            for (int32_t r = 0; r < M; ++r) {
                const double *binv_row = &B_inv[(size_t)r * (size_t)M];
                double acc = 0.0;
                for (int32_t k = start; k < end; ++k) {
                    acc += binv_row[csc->row_indices[k]] * (sign_col * csc->values[k]);
                }
                d_col[r] = acc;
            }
        } else {
            for (int32_t i = 0; i < M; ++i) {
                col_aq[i] = sign_col * dense->data[(size_t)i * (size_t)N + (size_t)orig_col];
            }
            for (int32_t r = 0; r < M; ++r) {
                const double *binv_row = &B_inv[(size_t)r * (size_t)M];
                double acc = 0.0;
                for (int32_t i = 0; i < M; ++i) {
                    acc += binv_row[i] * col_aq[i];
                }
                d_col[r] = acc;
            }
        }

        /* PASO 4: Ratio Test */
        double max_step = ub[entering_q] - lb[entering_q];
        int32_t leaving_row = -1;
        VarState leaving_new_state = VAR_AT_LB;
        double best_pivot_abs = 0.0;

        for (int32_t r = 0; r < M; ++r) {
            double d_val = move_dir * d_col[r];
            if (fabs(d_val) <= EPS_PIVOT) continue;

            int32_t b_var = basis[r];
            double ratio = 0.0;
            VarState target_state = VAR_AT_LB;

            if (d_val > EPS_PIVOT) {
                ratio = (x[b_var] - lb[b_var]) / d_val;
                target_state = VAR_AT_LB;
            } else {
                ratio = (ub[b_var] - x[b_var]) / (-d_val);
                target_state = VAR_AT_UB;
            }

            if (ratio < 0.0) ratio = 0.0;

            if (ratio < max_step - 1e-11 ||
               (fabs(ratio - max_step) <= 1e-11 && fabs(d_col[r]) > best_pivot_abs)) {
                max_step = ratio;
                leaving_row = r;
                leaving_new_state = target_state;
                best_pivot_abs = fabs(d_col[r]);
            }
        }

        /* PASO 5: Actualizar variables y Base */
        if (leaving_row == -1) {
            x[entering_q] += move_dir * max_step;
            for (int32_t r = 0; r < M; ++r) {
                x[basis[r]] -= move_dir * max_step * d_col[r];
            }
            state[entering_q] = (state[entering_q] == VAR_AT_LB) ? VAR_AT_UB : VAR_AT_LB;
        } else {
            for (int32_t r = 0; r < M; ++r) {
                x[basis[r]] -= move_dir * max_step * d_col[r];
            }
            x[entering_q] += move_dir * max_step;

            int32_t leaving_var = basis[leaving_row];
            x[leaving_var] = (leaving_new_state == VAR_AT_LB) ? lb[leaving_var] : ub[leaving_var];
            state[leaving_var] = leaving_new_state;

            basis[leaving_row] = entering_q;
            state[entering_q]  = VAR_BASIC;

            double pivot_elem = d_col[leaving_row];
            double inv_pivot  = 1.0 / pivot_elem;
            double *piv_row_ptr = &B_inv[(size_t)leaving_row * (size_t)M];

            for (int32_t c = 0; c < M; ++c) {
                piv_row_ptr[c] *= inv_pivot;
            }

            for (int32_t r = 0; r < M; ++r) {
                if (r == leaving_row) continue;
                double factor = d_col[r];
                if (fabs(factor) > 1e-14) {
                    double *row_ptr = &B_inv[(size_t)r * (size_t)M];
                    for (int32_t c = 0; c < M; ++c) {
                        row_ptr[c] -= factor * piv_row_ptr[c];
                    }
                }
            }
        }

        if (phase == 1) p1_iters++;
        else p2_iters++;
        total_iter++;
    }

    clock_gettime(CLOCK_MONOTONIC, &t_end);

    SimplexResult *res = (SimplexResult*)malloc(sizeof(SimplexResult));
    res->status            = status;
    res->phase1_iterations = p1_iters;
    res->phase2_iterations = p2_iters;
    res->total_iterations  = total_iter;
    res->solve_time_ms     = elapsed_ms(t_start, t_end);
    res->pricing_time_ms   = pricing_accum_ms;
    res->fluxes            = (double*)calloc((size_t)N, sizeof(double));
    res->objective_value   = 0.0;
    res->max_bound_violation = 0.0;

    for (int32_t j = 0; j < N; ++j) {
        double vj = x[j] - x[N + j];
        res->fluxes[j] = vj;
        res->objective_value += bounds->objective[j] * vj;

        if (vj < bounds->lower_bounds[j]) {
            double viol = bounds->lower_bounds[j] - vj;
            if (viol > res->max_bound_violation) res->max_bound_violation = viol;
        }
        if (vj > bounds->upper_bounds[j]) {
            double viol = vj - bounds->upper_bounds[j];
            if (viol > res->max_bound_violation) res->max_bound_violation = viol;
        }
    }

    double *sv = (double*)calloc((size_t)M, sizeof(double));
    if (csc != NULL) {
        csc_matvec(csc, res->fluxes, sv);
    } else {
        dense_matvec(dense, res->fluxes, sv);
    }
    double max_res = 0.0;
    for (int32_t i = 0; i < M; ++i) {
        if (fabs(sv[i]) > max_res) max_res = fabs(sv[i]);
    }
    res->max_residual = max_res;

    free(sv); free(v_init); free(sv_init);
    free(lb); free(ub); free(obj); free(x); free(state);
    free(basis); free(art_sign); free(B_inv); free(pi); free(d_col); free(col_aq);

    return res;
}

SimplexResult* simplex_solve_csc(const CSCMatrix *S, const FBAModelBounds *bounds, int32_t max_iter) {
    return revised_simplex_two_phase(S, NULL, bounds, max_iter);
}

SimplexResult* simplex_solve_dense(const DenseMatrix *S, const FBAModelBounds *bounds, int32_t max_iter) {
    return revised_simplex_two_phase(NULL, S, bounds, max_iter);
}

void simplex_result_free(SimplexResult *res) {
    if (!res) return;
    free(res->fluxes);
    free(res);
}
