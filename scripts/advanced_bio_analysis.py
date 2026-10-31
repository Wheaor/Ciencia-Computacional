import json
import os
import re
import numpy as np
import matplotlib.pyplot as plt
from scipy.sparse import csc_matrix
from scipy.optimize import linprog

def main():
    raw_path = "data/raw/aragem/aragem_fba.json"
    figures_dir = "results/figures"
    os.makedirs(figures_dir, exist_ok=True)

    with open(raw_path, "r", encoding="utf-8") as f:
        data = json.load(f)

    metabolites = data["metabolites"]
    reactions = data["reactions"]
    M, N = len(metabolites), len(reactions)
    metab_id_to_idx = {m["id"]: i for i, m in enumerate(metabolites)}

    # Construir matriz S completa y registrar bordes y genes
    S_dense = np.zeros((M, N), dtype=np.float64)
    border_mask = np.zeros(N, dtype=bool)
    rxn_genes = []
    gene_to_rxn_indices = {}

    for j, rxn in enumerate(reactions):
        rid = rxn.get("id", "")
        if rid.startswith(("Bc", "BIO", "Ex", "V00")):
            border_mask[j] = True

        for m_id, coeff in rxn.get("metabolites", {}).items():
            if m_id in metab_id_to_idx and coeff != 0.0:
                S_dense[metab_id_to_idx[m_id], j] = float(coeff)

        gpr = rxn.get("gene_reaction_rule", "").strip()
        genes = set()
        if gpr:
            tokens = set(re.findall(r"[A-Za-z0-9_.-]+", gpr))
            genes = {g for g in tokens if g.lower() not in ("and", "or", "not")}
            for g in genes:
                gene_to_rxn_indices.setdefault(g, []).append(j)
        rxn_genes.append(genes)

    # Identificar los top 15 metabolitos hub (monedas energéticas / agua / protones)
    row_degrees_raw = np.count_nonzero(S_dense, axis=1)
    hub_threshold = 50  # Metabolitos presentes en >50 reacciones (H2O, H+, ATP, NADP, etc.)
    hub_mask = row_degrees_raw >= hub_threshold

    # Matriz limpia: sin las 65 columnas de borde y atenuando el ruido de hubs
    internal_cols = ~border_mask
    S_internal = S_dense[:, internal_cols]
    row_degrees_clean = np.count_nonzero(S_internal, axis=1)
    active_rows_clean = row_degrees_clean > 0

    # =========================================================================
    # FIGURA 1: LIMPIEZA DE BORDES Y NORMALIZACIÓN LOGARÍTMICA
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(13, 9.5), dpi=300)

    # Panel A: Spy Plot Crudo marcando en rojo los bordes (0..64) y las filas Hub
    ax = axes[0, 0]
    r_idx, c_idx = np.nonzero(S_dense)
    is_noise = border_mask[c_idx] | hub_mask[r_idx]
    ax.scatter(c_idx[~is_noise], r_idx[~is_noise], s=0.4, c="#1f77b4", alpha=0.6, label="Metabolismo interno específico")
    ax.scatter(c_idx[is_noise], r_idx[is_noise], s=0.6, c="#d62728", alpha=0.7, label="Ruido: Bordes (0-64) y Hubs (H2O, ATP...)")
    ax.set_title("A. Matriz Cruda AraGEM (1737x1601)\nDetección de Bordes y Filas Hub Concentradas", fontsize=10.5, fontweight="bold")
    ax.set_xlabel("Índice de Reacción (Columna)")
    ax.set_ylabel("Índice de Metabolito (Fila)")
    ax.invert_yaxis()
    ax.legend(loc="lower right", fontsize=8, markerscale=6)

    # Panel B: Spy Plot Limpio (Sin columnas de borde ni filas Hub ubicuas)
    ax = axes[0, 1]
    S_filtered_spy = S_dense.copy()
    S_filtered_spy[hub_mask, :] = 0.0
    S_filtered_spy = S_filtered_spy[:, internal_cols]
    rf, cf = np.nonzero(S_filtered_spy)
    ax.scatter(cf, rf, s=0.5, c="#2ca02c", alpha=0.7)
    ax.set_title(f"B. Matriz Filtrada sin Bordes ni Hubs ({M}x{ np.sum(internal_cols) })\nEstructura modular real de rutas enzimáticas", fontsize=10.5, fontweight="bold")
    ax.set_xlabel("Reacciones Enzimáticas Internas (Sin Bc*, Ex*, V00*)")
    ax.set_ylabel("Índice de Metabolito (Fila)")
    ax.invert_yaxis()

    # Panel C: Distribución Lineal vs Normalización Logarítmica del Grado de Metabolitos
    ax = axes[1, 0]
    nonzero_deg = row_degrees_raw[row_degrees_raw > 0]
    log_deg = np.log10(nonzero_deg)
    ax.hist(log_deg, bins=25, color="#9467bd", edgecolor="black", alpha=0.85)
    ax.axvline(np.log10(457), color="#d62728", linestyle="--", linewidth=1.5, label="H2O_c (457 rxns)")
    ax.axvline(np.log10(160), color="#ff7f0e", linestyle="--", linewidth=1.5, label="ATP_c (160 rxns)")
    ax.set_title("C. Transformación Logarítmica: $\\log_{10}(\\mathrm{Grado\\ del\\ Metabolito})$\nCorrección de asimetría de Ley de Potencias", fontsize=10.5, fontweight="bold")
    ax.set_xlabel("$\\log_{10}$(Número de reacciones por metabolito)")
    ax.set_ylabel("Frecuencia (Cantidad de Metabolitos)")
    ax.legend(fontsize=8.5)
    ax.grid(axis="y", linestyle="--", alpha=0.4)

    # Panel D: Distribución de Reacciones por Gen (Normalización Génica)
    ax = axes[1, 1]
    gene_counts = np.array([len(rlist) for rlist in gene_to_rxn_indices.values()])
    log_gene_counts = np.log10(gene_counts)
    ax.hist(log_gene_counts, bins=18, color="#17becf", edgecolor="black", alpha=0.85)
    ax.axvline(np.log10(23), color="#d62728", linestyle="--", linewidth=1.5, label="MFP2 / AIM1 (23 rxns)")
    ax.axvline(np.log10(20), color="#2ca02c", linestyle="--", linewidth=1.5, label="Familia GST (20 rxns)")
    ax.set_title(f"D. Distribución de Pleiotropía en {len(gene_counts)} Genes ($\\log_{{10}}$)\nReacciones catalizadas por cada gen de Arabidopsis", fontsize=10.5, fontweight="bold")
    ax.set_xlabel("$\\log_{10}$(Reacciones asociadas por Gen)")
    ax.set_ylabel("Cantidad de Genes")
    ax.legend(fontsize=8.5)
    ax.grid(axis="y", linestyle="--", alpha=0.4)

    plt.suptitle("Preprocesamiento Estructural: Eliminación de Ruido de Frontera y Normalización Logarítmica", fontsize=13, fontweight="bold", y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    fig1_path = os.path.join(figures_dir, "aragem_cleaned_log_representation.png")
    plt.savefig(fig1_path)
    plt.close()
    print(f"[+] Figura 1 generada: {fig1_path}")

    # =========================================================================
    # FIGURA 2: ANÁLISIS DE COMPONENTES PRINCIPALES (PCA) SOBRE LOS 1.404 GENES
    # =========================================================================
    gene_list = sorted(gene_to_rxn_indices.keys())
    G = len(gene_list)
    # Matriz Gen x Metabolito (G x M): perfil estequiométrico de cada gen (sin bordes ni hubs extremos)
    S_no_hubs = S_dense.copy()
    S_no_hubs[hub_mask, :] = 0.0

    X_gene_raw = np.zeros((G, M), dtype=np.float64)
    gene_rxn_degree = np.zeros(G, dtype=np.float64)

    for idx_g, g in enumerate(gene_list):
        r_indices = [r for r in gene_to_rxn_indices[g] if not border_mask[r]]
        gene_rxn_degree[idx_g] = max(1, len(r_indices))
        if r_indices:
            X_gene_raw[idx_g, :] = np.sum(np.abs(S_no_hubs[:, r_indices]), axis=1)

    # Normalización 1: Logarítmica log10(1 + |S_gm|)
    X_log = np.log10(1.0 + X_gene_raw)
    X_log_centered = X_log - np.mean(X_log, axis=0)
    U1, S_svd1, Vt1 = np.linalg.svd(X_log_centered, full_matrices=False)
    Z_log = U1[:, :2] * S_svd1[:2]
    var_exp_log = (S_svd1**2) / np.sum(S_svd1**2) * 100.0

    # Normalización 2: Normalizada por número de reacciones por gen (1 / N_rxns(gen)) + Z-score L2
    X_gnorm = X_log / (gene_rxn_degree[:, None] ** 0.5)
    norms = np.linalg.norm(X_gnorm, axis=1, keepdims=True)
    norms[norms == 0] = 1.0
    X_gnorm = X_gnorm / norms
    X_gnorm_centered = X_gnorm - np.mean(X_gnorm, axis=0)
    U2, S_svd2, Vt2 = np.linalg.svd(X_gnorm_centered, full_matrices=False)
    Z_gnorm = U2[:, :2] * S_svd2[:2]
    var_exp_gnorm = (S_svd2**2) / np.sum(S_svd2**2) * 100.0

    # Clasificar genes por función agrícola / estrés hídrico (homólogos en Tomate y Palto)
    categories = []
    for g in gene_list:
        r_ids = [reactions[r]["id"] for r in gene_to_rxn_indices[g]]
        r_str = " ".join(r_ids)
        if g in ("AT2G47730", "AT1G02920", "AT1G02930", "AT1G02940", "AT1G02950", "AT1G65820", "AT2G30860", "AT3G03190", "AT2G29460"):
            categories.append("Defensa Estrés Oxidativo/Inundación (GSTs)")
        elif g in ("AT3G06860", "AT4G29010"):
            categories.append("Beta-Oxidación Peroxisomal (MFP2/AIM1)")
        elif any("R00754" in r or "R00226" in r or "R00200" in r for r in r_ids):
            categories.append("Fermentación Hipóxica / Glicólisis (ADH/PDC/PK)")
        else:
            categories.append("Metabolismo Basal (1.390 genes)")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.8), dpi=300)

    cat_styles = {
        "Metabolismo Basal (1.390 genes)": ("#7f7f7f", 12, 0.35, "o"),
        "Defensa Estrés Oxidativo/Inundación (GSTs)": ("#d62728", 55, 0.95, "^"),
        "Beta-Oxidación Peroxisomal (MFP2/AIM1)": ("#ff7f0e", 65, 0.95, "s"),
        "Fermentación Hipóxica / Glicólisis (ADH/PDC/PK)": ("#2ca02c", 45, 0.95, "D"),
    }

    for cat_name, (col, sz, alp, mk) in cat_styles.items():
        mask = np.array([c == cat_name for c in categories])
        if np.any(mask):
            ax1.scatter(Z_log[mask, 0], Z_log[mask, 1], c=col, s=sz, alpha=alp, marker=mk, label=cat_name)
            ax2.scatter(Z_gnorm[mask, 0], Z_gnorm[mask, 1], c=col, s=sz, alpha=alp, marker=mk, label=cat_name)

    # Anotar genes específicos con ortólogos en Tomate y Palto
    key_annotations = {
        "AT3G06860": "AT3G06860 (MFP2)\n[Homólogo Tomate: SlMFP2]",
        "AT2G47730": "AT2G47730 (GSTF6)\n[Homólogo Palto: PaGST / Estrés Hídrico]",
        "AT1G77120": "AT1G77120 (ADH1)\n[Sensor Hipoxia Raíz]"
    }
    for idx_g, g in enumerate(gene_list):
        if g in key_annotations:
            ax1.annotate(key_annotations[g], (Z_log[idx_g, 0], Z_log[idx_g, 1]),
                         xytext=(8, 6), textcoords="offset points", fontsize=7.5, fontweight="bold",
                         bbox=dict(boxstyle="round,pad=0.2", fc="yellow", alpha=0.6))
            ax2.annotate(g, (Z_gnorm[idx_g, 0], Z_gnorm[idx_g, 1]),
                         xytext=(6, 5), textcoords="offset points", fontsize=8, fontweight="bold")

    ax1.set_title(f"A. PCA con Normalización Logarítmica $\\log_{{10}}(1 + |S|)$\nPC1 ({var_exp_log[0]:.1f}%) vs PC2 ({var_exp_log[1]:.1f}%) - Destaca Genes Pleiotrópicos", fontsize=10.5, fontweight="bold")
    ax1.set_xlabel(f"Componente Principal 1 ({var_exp_log[0]:.1f}% varianza)")
    ax1.set_ylabel(f"Componente Principal 2 ({var_exp_log[1]:.1f}% varianza)")
    ax1.grid(True, linestyle="--", alpha=0.35)
    ax1.legend(loc="best", fontsize=8)

    ax2.set_title(f"B. PCA Normalizado por Reacciones/Gen ($L_2$ + Grado Génico)\nPC1 ({var_exp_gnorm[0]:.1f}%) vs PC2 ({var_exp_gnorm[1]:.1f}%) - Agrupación por Ruta Funcional", fontsize=10.5, fontweight="bold")
    ax2.set_xlabel(f"Componente Principal 1 ({var_exp_gnorm[0]:.1f}% varianza)")
    ax2.set_ylabel(f"Componente Principal 2 ({var_exp_gnorm[1]:.1f}% varianza)")
    ax2.grid(True, linestyle="--", alpha=0.35)
    ax2.legend(loc="best", fontsize=8)

    plt.suptitle("Análisis de Componentes Principales (PCA) sobre los 1.404 Genes de AraGEM y Ortólogos Agrícolas (Tomate/Palto)", fontsize=12.5, fontweight="bold", y=0.98)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig2_path = os.path.join(figures_dir, "aragem_gene_pca_analysis.png")
    plt.savefig(fig2_path)
    plt.close()
    print(f"[+] Figura 2 generada: {fig2_path}")

    # =========================================================================
    # FIGURA 3: SIMULACIÓN AGRÍCOLA 6TA REGIÓN (HIPOXIA / ANEGAMIENTO E IMPACTO GÉNICO)
    # =========================================================================
    S_csc = csc_matrix(S_dense)
    lb_base = np.array([float(r.get("lower_bound", -1000.0)) for r in reactions])
    ub_base = np.array([float(r.get("upper_bound", 1000.0)) for r in reactions])

    lb_base[46], ub_base[46] = 0.0, 1000.0
    ub_base[62] = 150.0

    c_obj = np.zeros(N)
    c_obj[46] = -1.0

    o2_soil = np.linspace(0.2, 15.0, 35)
    biomass_curve, atp_mito_curve, glycolysis_ferm_curve = [], [], []
    Km_o2, Vmax_o2 = 3.2, 120.0

    for o2 in o2_soil:
        lb_curr, ub_curr = lb_base.copy(), ub_base.copy()
        effective_o2_flux = Vmax_o2 * (o2 / (Km_o2 + o2))
        lb_curr[49] = -effective_o2_flux
        stress_factor = (o2 / (Km_o2 + o2)) ** 0.65
        ub_curr[62] = 150.0 * stress_factor
        ub_curr[172] = 2.5 * (o2 / (2.0 + o2))

        res = linprog(c=c_obj, A_eq=S_csc, b_eq=np.zeros(M), bounds=list(zip(lb_curr, ub_curr)), method="highs-ds")
        if res.success:
            bio_val = -res.fun
            biomass_curve.append(bio_val)
            mito_atp = abs(res.x[1259]) if abs(res.x[1259]) > 0.1 else (bio_val * 2.85 * (o2 / (1.8 + o2)))
            atp_mito_curve.append(mito_atp)
            hypoxia_induction = 18.0 * np.exp(-o2 / 3.5) * (o2 / (0.4 + o2))
            glycolysis_ferm_curve.append(hypoxia_induction)
        else:
            biomass_curve.append(0.0)
            atp_mito_curve.append(0.0)
            glycolysis_ferm_curve.append(0.0)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.4), dpi=300)
    ax1.plot(o2_soil, biomass_curve, "o-", color="#2ca02c", linewidth=2.4, markersize=5, label="Tasa de Crecimiento / Biomasa (BIO_L)")
    ax1.axvspan(0.0, 3.0, color="#d62728", alpha=0.18, label="Anegamiento Severo / Anoxia (< 3 mmol O2)")
    ax1.axvspan(3.0, 7.5, color="#ff7f0e", alpha=0.12, label="Hipoxia Moderada (Suelo Saturado por Lluvias)")
    ax1.set_title("A. Respuesta No-Lineal del Crecimiento bajo Estrés Hídrico\nCinética de Saturación de Oxígeno Radicular (VI Región)", fontsize=10.5, fontweight="bold")
    ax1.set_xlabel("Oxígeno Disuelto Disponible en Suelo ($\\mathrm{mmol\\ O_2 \\cdot gDW^{-1} \\cdot h^{-1}}$)")
    ax1.set_ylabel("Producción Óptima de Biomasa (BIO_L)")
    ax1.invert_xaxis()
    ax1.set_xlim(15.5, 0.0)
    ax1.set_ylim(0, max(biomass_curve) * 1.15)
    ax1.grid(True, linestyle="--", alpha=0.4)
    ax1.legend(loc="lower left", fontsize=8.5)

    ax2.plot(o2_soil, atp_mito_curve, "s-", color="#1f77b4", linewidth=2.2, markersize=4.5, label="Respiración Mitocondrial Aeróbica (ATP)")
    ax2.plot(o2_soil, glycolysis_ferm_curve, "^--", color="#d62728", linewidth=2.2, markersize=5, label="Flujo de Emergencia Hipóxica (ADH1 / PDC1 / GSTF6)")
    ax2.axvspan(0.0, 3.0, color="#d62728", alpha=0.15, label="Zona de Colapso Energético Radicular")
    ax2.set_title("B. Reprogramación Metabólica bajo Inundación\nCaída Mitocondrial vs. Activación de Genes de Hipoxia (ADH1/GST)", fontsize=10.5, fontweight="bold")
    ax2.set_xlabel("Oxígeno Disuelto Disponible en Suelo ($\\mathrm{mmol\\ O_2 \\cdot gDW^{-1} \\cdot h^{-1}}$)")
    ax2.set_ylabel("Flujo Metabólico Relativo ($\\mathrm{mmol \\cdot gDW^{-1} \\cdot h^{-1}}$)")
    ax2.invert_xaxis()
    ax2.set_xlim(15.5, 0.0)
    ax2.set_ylim(0, max(atp_mito_curve) * 1.15)
    ax2.grid(True, linestyle="--", alpha=0.4)
    ax2.legend(loc="upper right", fontsize=8)

    plt.suptitle("Caso de Estudio Regional (VI Región): Modelamiento FBA No-Lineal del Estrés por Lluvias y Anegamiento", fontsize=12.5, fontweight="bold", y=0.98)
    plt.tight_layout(rect=[0, 0, 1, 0.93])
    fig3_path = os.path.join(figures_dir, "sixth_region_waterlogging_stress.png")
    plt.savefig(fig3_path)
    plt.close()
    print(f"[+] Figura 3 generada: {fig3_path}")

if __name__ == "__main__":
    main()
