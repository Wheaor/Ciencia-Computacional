import numpy as np
from scipy.sparse import csc_matrix
from scipy.optimize import linprog

def main():
    prefix = "data/processed/aragem"
    dims = np.fromfile(f"{prefix}_dims.bin", dtype=np.int32)
    M, N, nnz = dims[0], dims[1], dims[2]

    values = np.fromfile(f"{prefix}_csc_values.bin", dtype=np.float64)
    row_indices = np.fromfile(f"{prefix}_csc_row_indices.bin", dtype=np.int32)
    col_pointers = np.fromfile(f"{prefix}_csc_col_pointers.bin", dtype=np.int32)
    lb = np.fromfile(f"{prefix}_lower_bounds.bin", dtype=np.float64)
    ub = np.fromfile(f"{prefix}_upper_bounds.bin", dtype=np.float64)
    obj = np.fromfile(f"{prefix}_objective.bin", dtype=np.float64)

    S_csc = csc_matrix((values, row_indices, col_pointers), shape=(M, N))
    b_eq = np.zeros(M, dtype=np.float64)

    print("============================================================")
    print("   VERIFICACIÓN DE GROUND TRUTH (ORÁCULO DE REFERENCIA)     ")
    print("============================================================")

    # Escenario 1: Configuración nativa del archivo (BIO_L = 0.11, minimizar Ex16)
    bounds_native = list(zip(lb, ub))
    res_min_photons = linprog(c=obj, A_eq=S_csc, b_eq=b_eq, bounds=bounds_native, method="highs-ds")
    print("[Escenario 1: Nativo - Minimizar Fotones (Ex16) con BIO_L fijo = 0.11]")
    print(f"  Estado             : {res_min_photons.message}")
    print(f"  Valor Objetivo     : {res_min_photons.fun:.8f}")
    print(f"  Flujo Fotones Ex16 : {res_min_photons.x[62]:.8f}")
    print(f"  Flujo Biomasa BIO_L: {res_min_photons.x[46]:.8f}")
    print(f"  Iteraciones Simplex: {res_min_photons.nit}")
    print("------------------------------------------------------------")

    # Escenario 2: Maximizar Biomasa (BIO_L) limitando Fotones (Ex16 <= flujo hallado o 100)
    lb_max = lb.copy()
    ub_max = ub.copy()
    lb_max[46] = 0.0
    ub_max[46] = 1000.0
    photon_limit = res_min_photons.x[62] if res_min_photons.success else 100.0
    ub_max[62] = photon_limit

    c_max_bio = np.zeros(N, dtype=np.float64)
    c_max_bio[46] = -1.0  # Negativo porque linprog minimiza por defecto

    bounds_max = list(zip(lb_max, ub_max))
    res_max_bio = linprog(c=c_max_bio, A_eq=S_csc, b_eq=b_eq, bounds=bounds_max, method="highs-ds")
    print(f"[Escenario 2: Canónico - Maximizar Biomasa (BIO_L) con Ex16 <= {photon_limit:.4f}]")
    print(f"  Estado             : {res_max_bio.message}")
    print(f"  Biomasa Máxima     : {-res_max_bio.fun:.8f}")
    print(f"  Flujo Fotones Ex16 : {res_max_bio.x[62]:.8f}")
    print(f"  Iteraciones Simplex: {res_max_bio.nit}")
    print("============================================================")

if __name__ == "__main__":
    main()
