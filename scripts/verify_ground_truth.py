import json
import numpy as np
from scipy.sparse import csc_matrix
from scipy.optimize import linprog


def load_raw_json(path):
    with open(path, "r", encoding="utf-8") as f:
        data = json.load(f)
    metabolites = data["metabolites"]
    reactions = data["reactions"]
    M, N = len(metabolites), len(reactions)
    m_idx = {m["id"]: i for i, m in enumerate(metabolites)}
    r_idx = {r["id"]: j for j, r in enumerate(reactions)}

    vals, rows, ptrs = [], [], [0]
    lb = np.zeros(N, dtype=np.float64)
    ub = np.zeros(N, dtype=np.float64)
    obj = np.zeros(N, dtype=np.float64)

    for j, rxn in enumerate(reactions):
        lb[j] = float(rxn.get("lower_bound", -1000.0))
        ub[j] = float(rxn.get("upper_bound", 1000.0))
        obj[j] = float(rxn.get("objective_coefficient", 0.0))
        entries = sorted(
            (m_idx[mid], float(c))
            for mid, c in rxn.get("metabolites", {}).items()
            if mid in m_idx and c != 0.0
        )
        for ri, c in entries:
            rows.append(ri)
            vals.append(c)
        ptrs.append(len(vals))

    S = csc_matrix((vals, rows, ptrs), shape=(M, N))
    return S, lb, ub, obj, r_idx


def main():
    raw_path = "data/raw/aragem/aragem_fba.json"
    S_raw, lb_raw, ub_raw, obj_raw, r_idx = load_raw_json(raw_path)
    M, _ = S_raw.shape
    b_eq = np.zeros(M, dtype=np.float64)
    bio_i = r_idx["BIO_L"]
    ex16_i = r_idx["Ex16"]

    print("============================================================")
    print("   VERIFICACION DE GROUND TRUTH   ")
    print("============================================================")

    res_native = linprog(
        c=obj_raw, A_eq=S_raw, b_eq=b_eq,
        bounds=list(zip(lb_raw, ub_raw)), method="highs-ds"
    )
    print("[Escenario 1: JSON Nativo - Minimizar Ex16 con BIO_L fijo = 0.11]")
    print(f"  Estado             : {res_native.message}")
    print(f"  Valor Objetivo     : {res_native.fun:.8f}")
    print(f"  Flujo Fotones Ex16 : {res_native.x[ex16_i]:.8f}")
    print(f"  Flujo Biomasa BIO_L: {res_native.x[bio_i]:.8f}")
    print(f"  Iteraciones Simplex: {res_native.nit}")
    print("------------------------------------------------------------")

    prefix = "data/processed/aragem"
    dims = np.fromfile(f"{prefix}_dims.bin", dtype=np.int32)
    values = np.fromfile(f"{prefix}_csc_values.bin", dtype=np.float64)
    row_indices = np.fromfile(f"{prefix}_csc_row_indices.bin", dtype=np.int32)
    col_pointers = np.fromfile(f"{prefix}_csc_col_pointers.bin", dtype=np.int32)
    lb_bin = np.fromfile(f"{prefix}_lower_bounds.bin", dtype=np.float64)
    ub_bin = np.fromfile(f"{prefix}_upper_bounds.bin", dtype=np.float64)
    obj_bin = np.fromfile(f"{prefix}_objective.bin", dtype=np.float64)

    S_bin = csc_matrix((values, row_indices, col_pointers), shape=(dims[0], dims[1]))
    res_canon = linprog(
        c=-obj_bin, A_eq=S_bin, b_eq=np.zeros(dims[0]),
        bounds=list(zip(lb_bin, ub_bin)), method="highs-ds"
    )
    print("[Escenario 2: Binarios Canonicos (.bin) - Maximizar BIO_L (Ex16 <= 1000)]")
    print(f"  Estado             : {res_canon.message}")
    print(f"  Biomasa Maxima     : {-res_canon.fun:.8f}")
    print(f"  Flujo Fotones Ex16 : {res_canon.x[ex16_i]:.8f}")
    print(f"  Iteraciones Simplex: {res_canon.nit}")
    print("============================================================")


if __name__ == "__main__":
    main()
