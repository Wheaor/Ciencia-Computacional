import json
import os
import numpy as np
from scipy.sparse import csc_matrix
from scipy.optimize import linprog

def process_model(raw_path, prefix_name, force_canonical_aragem=False):
    processed_dir = "data/processed"
    os.makedirs(processed_dir, exist_ok=True)

    with open(raw_path, "r", encoding="utf-8") as f:
        data = json.load(f)

    metabolites = data.get("metabolites", [])
    reactions = data.get("reactions", [])

    M = len(metabolites)
    N = len(reactions)
    metab_id_to_idx = {m["id"]: idx for idx, m in enumerate(metabolites)}

    values = []
    row_indices = []
    col_pointers = [0]

    lower_bounds = np.zeros(N, dtype=np.float64)
    upper_bounds = np.zeros(N, dtype=np.float64)
    objective = np.zeros(N, dtype=np.float64)

    nnz_counter = 0
    bio_idx = -1

    for j, rxn in enumerate(reactions):
        rxn_id = rxn.get("id", "")
        lower_bounds[j] = float(rxn.get("lower_bound", -1000.0))
        upper_bounds[j] = float(rxn.get("upper_bound", 1000.0))
        objective[j] = float(rxn.get("objective_coefficient", 0.0))

        if rxn_id == "BIO_L":
            bio_idx = j

        rxn_metabs = rxn.get("metabolites", {})
        col_entries = []
        for m_id, coeff in rxn_metabs.items():
            if m_id in metab_id_to_idx and coeff != 0.0:
                col_entries.append((metab_id_to_idx[m_id], float(coeff)))

        col_entries.sort(key=lambda x: x[0])
        for row_idx, coeff in col_entries:
            row_indices.append(row_idx)
            values.append(coeff)
            nnz_counter += 1

        col_pointers.append(nnz_counter)

    if force_canonical_aragem and bio_idx != -1:
        objective[:] = 0.0
        lower_bounds[bio_idx] = 0.0
        upper_bounds[bio_idx] = 1000.0
        objective[bio_idx] = 1.0

    dims = np.array([M, N, nnz_counter], dtype=np.int32)
    values = np.array(values, dtype=np.float64)
    row_indices = np.array(row_indices, dtype=np.int32)
    col_pointers = np.array(col_pointers, dtype=np.int32)

    out_prefix = os.path.join(processed_dir, prefix_name)
    dims.tofile(f"{out_prefix}_dims.bin")
    values.tofile(f"{out_prefix}_csc_values.bin")
    row_indices.tofile(f"{out_prefix}_csc_row_indices.bin")
    col_pointers.tofile(f"{out_prefix}_csc_col_pointers.bin")
    lower_bounds.tofile(f"{out_prefix}_lower_bounds.bin")
    upper_bounds.tofile(f"{out_prefix}_upper_bounds.bin")
    objective.tofile(f"{out_prefix}_objective.bin")

    # Calcular Ground Truth con HiGHS
    S_csc = csc_matrix((values, row_indices, col_pointers), shape=(M, N))
    res = linprog(c=-objective, A_eq=S_csc, b_eq=np.zeros(M), bounds=list(zip(lower_bounds, upper_bounds)), method="highs-ds")
    gt_val = -res.fun if res.success else 0.0
    sparsity = (1.0 - (nnz_counter / (M * N))) * 100.0

    print(f"[+] Modelo '{prefix_name}' exportado:")
    print(f"    Dimensiones: M={M}, N={N}, nnz={nnz_counter} (Esparcidad: {sparsity:.2f}%)")
    print(f"    Óptimo Referencia (SciPy HiGHS): {gt_val:.8f} ({res.nit} iteraciones)\n")

def main():
    print("============================================================")
    print("   PREPROCESAMIENTO DE MODELOS METABÓLICOS (CONTROL Y META) ")
    print("============================================================")
    if os.path.exists("data/raw/e_coli_core/e_coli_core.json"):
        process_model("data/raw/e_coli_core/e_coli_core.json", "ecoli", force_canonical_aragem=False)
    process_model("data/raw/aragem/aragem_fba.json", "aragem", force_canonical_aragem=True)

if __name__ == "__main__":
    main()
