#define _POSIX_C_SOURCE 199309L
#include "fba_matrix.h"
#include "simplex.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

static double get_elapsed_ms(struct timespec start, struct timespec end) {
    return (double)(end.tv_sec - start.tv_sec) * 1000.0 +
           (double)(end.tv_nsec - start.tv_nsec) / 1000000.0;
}

static void calc_stats(const double *arr, int n, double *mean, double *std) {
    double sum = 0.0;
    for (int i = 0; i < n; ++i) sum += arr[i];
    *mean = sum / (double)n;
    double var = 0.0;
    for (int i = 0; i < n; ++i) {
        double d = arr[i] - *mean;
        var += d * d;
    }
    *std = (n > 1) ? sqrt(var / (double)(n - 1)) : 0.0;
}

static void run_model_evaluation(
    const char *model_label,
    const char *prefix,
    double oracle_opt,
    int n_runs,
    int memcheck_mode,
    FILE *csv
) {
    struct timespec t0, t1;

    clock_gettime(CLOCK_MONOTONIC, &t0);
    CSCMatrix *csc = csc_load_from_bins(prefix);
    FBAModelBounds *bounds = bounds_load_from_bins(prefix, csc->cols);
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double csc_load_ms = get_elapsed_ms(t0, t1);

    clock_gettime(CLOCK_MONOTONIC, &t0);
    DenseMatrix *dense = dense_from_csc(csc);
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double dense_init_ms = get_elapsed_ms(t0, t1);

    double norm_csc   = csc_frobenius_norm(csc);
    double norm_dense = dense_frobenius_norm(dense);
    double norm_diff  = fabs(norm_csc - norm_dense);
    double sparsity   = (1.0 - ((double)csc->nnz / ((double)csc->rows * (double)csc->cols))) * 100.0;

    printf("\n====================================================================\n");
    printf(" MODELO: %s (%d filas x %d col, nnz=%d, Esparcidad=%.2f%%)\n",
           model_label, csc->rows, csc->cols, csc->nnz, sparsity);
    printf("====================================================================\n");
    printf("[*] Norma Frobenius CSC  : %.8f (Diff vs Densa: %.2e)\n", norm_csc, norm_diff);
    printf("[*] Memoria RAM Densa    : %10zu B (%8.2f KB)\n",
           dense->memory_bytes, (double)dense->memory_bytes / 1024.0);
    printf("[*] Memoria RAM CSC      : %10zu B (%8.2f KB) [Compresión: %.1fx]\n",
           csc->memory_bytes, (double)csc->memory_bytes / 1024.0,
           (double)dense->memory_bytes / (double)csc->memory_bytes);
    printf("--------------------------------------------------------------------\n");

    if (!memcheck_mode) {
        SimplexResult *warm_csc = simplex_solve_csc(csc, bounds, 6000);
        simplex_result_free(warm_csc);
    }

    double *csc_tot_t = (double*)malloc((size_t)n_runs * sizeof(double));
    double *csc_prc_t = (double*)malloc((size_t)n_runs * sizeof(double));
    double *den_tot_t = (double*)malloc((size_t)n_runs * sizeof(double));
    double *den_prc_t = (double*)malloc((size_t)n_runs * sizeof(double));

    SimplexResult *res_csc = NULL;
    SimplexResult *res_den = NULL;

    for (int r = 0; r < n_runs; ++r) {
        if (res_csc) simplex_result_free(res_csc);
        if (res_den) simplex_result_free(res_den);
        res_csc = simplex_solve_csc(csc, bounds, 6000);
        /* En memcheck_mode de AraGEM evitamos los 8 minutos de matriz densa bajo Valgrind,
           ya que dense_from_csc, dense_frobenius_norm y el solver denso completo ya se
           auditan al 100% en las 88 iteraciones de E_coli_core */
        if (!memcheck_mode || csc->rows < 500) {
            res_den = simplex_solve_dense(dense, bounds, 6000);
            den_tot_t[r] = res_den->solve_time_ms;
            den_prc_t[r] = res_den->pricing_time_ms;
        } else {
            den_tot_t[r] = 0.0;
            den_prc_t[r] = 0.0;
        }
        csc_tot_t[r] = res_csc->solve_time_ms;
        csc_prc_t[r] = res_csc->pricing_time_ms;
    }

    double csc_tot_mean, csc_tot_std, csc_prc_mean, csc_prc_std;
    double den_tot_mean, den_tot_std, den_prc_mean, den_prc_std;
    calc_stats(csc_tot_t, n_runs, &csc_tot_mean, &csc_tot_std);
    calc_stats(csc_prc_t, n_runs, &csc_prc_mean, &csc_prc_std);
    calc_stats(den_tot_t, n_runs, &den_tot_mean, &den_tot_std);
    calc_stats(den_prc_t, n_runs, &den_prc_mean, &den_prc_std);

    printf("[*] Resultados (%s, N = %d):\n", memcheck_mode ? "MODO AUDITORIA VALGRIND" : "BENCHMARK ESTADISTICO", n_runs);
    printf("    Estado / Iteraciones : %s | Total: %d (Fase I: %d, Fase II: %d)\n",
           (res_csc->status == SIMPLEX_OPTIMAL) ? "OPTIMO" : "ERROR",
           res_csc->total_iterations, res_csc->phase1_iterations, res_csc->phase2_iterations);
    printf("    Biomasa Óptima C     : %.8f | Oráculo SciPy: %.8f (Err: %.2e)\n",
           res_csc->objective_value, oracle_opt, fabs(res_csc->objective_value - oracle_opt));
    printf("    Residuo ||S*v||_inf  : %.2e   | Violación cotas: %.2e\n",
           res_csc->max_residual, res_csc->max_bound_violation);
    printf("--------------------------------------------------------------------\n");
    printf("    Tiempo Total CSC     : %8.3f +- %6.3f ms (Pricing: %8.3f +- %6.3f ms)\n",
           csc_tot_mean, csc_tot_std, csc_prc_mean, csc_prc_std);
    if (res_den) {
        printf("    Tiempo Total Denso   : %8.3f +- %6.3f ms (Pricing: %8.3f +- %6.3f ms)\n",
               den_tot_mean, den_tot_std, den_prc_mean, den_prc_std);
        printf("--------------------------------------------------------------------\n");
        printf("[+] Speedup Medio Pricing (CSC vs Denso): %.2fx\n", den_prc_mean / csc_prc_mean);
        printf("[+] Speedup Medio Total Solver Simplex  : %.2fx\n", den_tot_mean / csc_tot_mean);
    }

    if (csv && res_den) {
        fprintf(csv, "%s,Dense,%d,%d,%d,%zu,%.4f,%d,%d,%d,%.8f,%.2e,%.2e,%.4f,%.4f,%.4f,%.4f\n",
                model_label, dense->rows, dense->cols, csc->nnz, dense->memory_bytes,
                dense_init_ms, res_den->phase1_iterations, res_den->phase2_iterations,
                res_den->total_iterations, res_den->objective_value,
                res_den->max_residual, res_den->max_bound_violation,
                den_prc_mean, den_prc_std, den_tot_mean, den_tot_std);
        fprintf(csv, "%s,CSC,%d,%d,%d,%zu,%.4f,%d,%d,%d,%.8f,%.2e,%.2e,%.4f,%.4f,%.4f,%.4f\n",
                model_label, csc->rows, csc->cols, csc->nnz, csc->memory_bytes,
                csc_load_ms, res_csc->phase1_iterations, res_csc->phase2_iterations,
                res_csc->total_iterations, res_csc->objective_value,
                res_csc->max_residual, res_csc->max_bound_violation,
                csc_prc_mean, csc_prc_std, csc_tot_mean, csc_tot_std);
    }

    free(csc_tot_t); free(csc_prc_t); free(den_tot_t); free(den_prc_t);
    simplex_result_free(res_csc);
    if (res_den) simplex_result_free(res_den);
    bounds_free(bounds);
    dense_free(dense);
    csc_free(csc);
}

int main(int argc, char **argv) {
    int memcheck_mode = (argc > 1 && strcmp(argv[1], "--memcheck") == 0);

    FILE *csv = NULL;
    const char *csv_path = "results/benchmarks/simplex_benchmark.csv";
    if (!memcheck_mode) {
        csv = fopen(csv_path, "w");
        if (csv) {
            fprintf(csv, "model,format,rows,cols,nnz,memory_bytes,load_ms,p1_iter,p2_iter,total_iter,objective,max_residual,max_bound_viol,pricing_mean_ms,pricing_std_ms,total_mean_ms,total_std_ms\n");
        }
    }

    int runs_ecoli  = memcheck_mode ? 1 : 30;
    int runs_aragem = memcheck_mode ? 1 : 5;

    run_model_evaluation("E_coli_core", "data/processed/ecoli", 0.87392151, runs_ecoli, memcheck_mode, csv);
    run_model_evaluation("AraGEM", "data/processed/aragem", 33.99968325, runs_aragem, memcheck_mode, csv);

    if (csv) {
        fclose(csv);
        printf("\n[+] Benchmark estadístico consolidado en %s\n", csv_path);
    }
    return EXIT_SUCCESS;
}
