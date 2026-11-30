import csv
import json
import os
import re
import numpy as np

def main():
    raw_path = "data/raw/aragem/aragem_fba.json"
    out_csv = "results/benchmarks/novel_gene_candidates.csv"
    os.makedirs(os.path.dirname(out_csv), exist_ok=True)

    with open(raw_path, "r", encoding="utf-8") as f:
        data = json.load(f)

    metabolites = data["metabolites"]
    reactions = data["reactions"]
    M, N = len(metabolites), len(reactions)
    metab_id_to_idx = {m["id"]: i for i, m in enumerate(metabolites)}

    S_dense = np.zeros((M, N), dtype=np.float64)
    border_mask = np.zeros(N, dtype=bool)
    gene_to_rxn_indices = {}

    for j, rxn in enumerate(reactions):
        rid = rxn.get("id", "")
        if rid.startswith(("Bc", "BIO", "Ex", "V00")):
            border_mask[j] = True
        for m_id, coeff in rxn.get("metabolites", {}).items():
            if m_id in metab_id_to_idx and coeff != 0.0:
                S_dense[metab_id_to_idx[m_id], j] = float(coeff)
        gpr = rxn.get("gene_reaction_rule", "").strip()
        if gpr:
            tokens = set(re.findall(r"[A-Za-z0-9_.-]+", gpr))
            genes = {g for g in tokens if g.lower() not in ("and", "or", "not")}
            for g in genes:
                gene_to_rxn_indices.setdefault(g, []).append(j)

    row_degrees_raw = np.count_nonzero(S_dense, axis=1)
    hub_mask = row_degrees_raw >= 50
    S_no_hubs = S_dense.copy()
    S_no_hubs[hub_mask, :] = 0.0

    gene_list = sorted(gene_to_rxn_indices.keys())
    G = len(gene_list)
    gene_to_idx = {g: i for i, g in enumerate(gene_list)}

    # 1. Replicar PCA Estequiométrico (scores1)
    X_gene_raw = np.zeros((G, M), dtype=np.float64)
    for idx_g, g in enumerate(gene_list):
        r_indices = [r for r in gene_to_rxn_indices[g] if not border_mask[r]]
        if r_indices:
            X_gene_raw[idx_g, :] = np.sum(np.abs(S_no_hubs[:, r_indices]), axis=1)

    active_m = np.std(X_gene_raw, axis=0) > 1e-6
    X_log = np.log10(1.0 + X_gene_raw[:, active_m])
    X_log_std = (X_log - np.mean(X_log, axis=0)) / (np.std(X_log, axis=0) + 1e-8)
    U1, S_svd1, _ = np.linalg.svd(X_log_std, full_matrices=False)
    scores1 = U1[:, :2] * S_svd1[:2]

    # 2. Replicar Matriz de 12 Descriptores Funcionales (F_std y Z_gnorm)
    comp_c = np.array([m["id"].endswith("_c") for m in metabolites], dtype=float)
    comp_p = np.array([m["id"].endswith("_p") for m in metabolites], dtype=float)
    comp_m = np.array([m["id"].endswith("_m") for m in metabolites], dtype=float)
    comp_x = np.array([m["id"].endswith("_x") for m in metabolites], dtype=float)
    atp_row = metab_id_to_idx.get("S_ATP_c", 561)
    nadh_row = metab_id_to_idx.get("S_NADH_c", 1231)
    h2o_row = metab_id_to_idx.get("S_H2O_c", 971)

    F_mat = np.zeros((G, 12), dtype=np.float64)
    for idx_g, g in enumerate(gene_list):
        r_idx = [r for r in gene_to_rxn_indices[g] if not border_mask[r]]
        if not r_idx:
            r_idx = gene_to_rxn_indices[g]
        sub_S = np.abs(S_dense[:, r_idx])
        deg_g = float(len(r_idx))
        F_mat[idx_g, 0] = np.log10(1.0 + deg_g)
        F_mat[idx_g, 1] = np.sum(sub_S.T @ comp_c) / deg_g
        F_mat[idx_g, 2] = np.sum(sub_S.T @ comp_p) / deg_g
        F_mat[idx_g, 3] = np.sum(sub_S.T @ comp_m) / deg_g
        F_mat[idx_g, 4] = np.sum(sub_S.T @ comp_x) / deg_g
        F_mat[idx_g, 5] = np.mean(np.count_nonzero(sub_S, axis=0))
        F_mat[idx_g, 6] = np.sum(sub_S[atp_row, :]) / deg_g
        F_mat[idx_g, 7] = np.sum(sub_S[nadh_row, :]) / deg_g
        F_mat[idx_g, 8] = np.sum(sub_S[h2o_row, :]) / deg_g
        rev_count = sum(1 for r in r_idx if reactions[r].get("lower_bound", 0) < 0)
        F_mat[idx_g, 9] = rev_count / deg_g
        F_mat[idx_g, 10] = scores1[idx_g, 0] / (deg_g ** 0.5)
        F_mat[idx_g, 11] = scores1[idx_g, 1] / (deg_g ** 0.5)

    F_std = (F_mat - np.mean(F_mat, axis=0)) / (np.std(F_mat, axis=0) + 1e-8)
    U2, S_svd2, _ = np.linalg.svd(F_std, full_matrices=False)
    Z_gnorm = U2[:, :2] * S_svd2[:2]

    # Genes ya clasificados como controles positivos en advanced_bio_analysis.py
    known_genes = {
        "AT2G47730", "AT1G02920", "AT1G02930", "AT1G02940", "AT1G02950",
        "AT1G65820", "AT2G30860", "AT3G03190", "AT2G29460",
        "AT3G06860", "AT4G29010", "AT1G77120", "AT4G33070"
    }

    anchors = {
        "AT3G06860": "MFP2 (Beta-Oxidacion Peroxisomal)",
        "AT2G47730": "GSTF6 (Defensa Oxidativa / ROS)",
        "AT1G77120": "ADH1 (Fermentacion Hipoxica)",
        "AT4G33070": "PDC1 (Ruta Anaerobica)"
    }

    comp_labels = ["Citosol", "Plastidio", "Mitocondria", "Peroxisoma"]
    rows_out = []

    print("==========================================================================================")
    print("  CANDIDATOS NOVEL POR VECINDAD EN ESPACIO FUNCIONAL PCA (GUILT-BY-ASSOCIATION)")
    print("==========================================================================================")

    for anchor_id, anchor_desc in anchors.items():
        if anchor_id not in gene_to_idx:
            continue
        a_idx = gene_to_idx[anchor_id]
        dist_12d = np.linalg.norm(F_std - F_std[a_idx], axis=1)
        dist_2d = np.linalg.norm(Z_gnorm - Z_gnorm[a_idx], axis=1)

        order = np.argsort(dist_12d)
        print(f"\n[*] ANCLA: {anchor_id} - {anchor_desc} (Rxns: {len(gene_to_rxn_indices[anchor_id])})")
        print(f"    {'Locus':<12} {'Dist_12D':<9} {'Dist_2D':<9} {'Rxns':<5} {'Comp_Dom':<12} {'Ejemplo de Reacciones en AraGEM'}")
        print("    " + "-" * 84)

        found = 0
        for idx in order:
            cand = gene_list[idx]
            if cand in known_genes:
                continue
            r_list = gene_to_rxn_indices[cand]
            comp_scores = F_mat[idx, 1:5]
            dom_comp = comp_labels[int(np.argmax(comp_scores))] if np.max(comp_scores) > 0 else "Otro"
            rxn_sample = "; ".join(
                f"{reactions[r]['id']}({reactions[r].get('name', '')[:28]})"
                for r in r_list[:2]
            )
            print(f"    {cand:<12} {dist_12d[idx]:<9.3f} {dist_2d[idx]:<9.3f} {len(r_list):<5} {dom_comp:<12} {rxn_sample}")
            rows_out.append({
                "anchor_locus": anchor_id,
                "anchor_pathway": anchor_desc,
                "candidate_locus": cand,
                "dist_12d_functional": f"{dist_12d[idx]:.4f}",
                "dist_2d_pca": f"{dist_2d[idx]:.4f}",
                "n_reactions": len(r_list),
                "dominant_compartment": dom_comp,
                "sample_reactions": rxn_sample
            })
            found += 1
            if found >= 5:
                break

    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows_out[0].keys()))
        writer.writeheader()
        writer.writerows(rows_out)

    print(f"\n[+] Tabla completa de candidatos exportada a: {out_csv}")

if __name__ == "__main__":
    main()
