import csv
import os
import numpy as np
import matplotlib.pyplot as plt

def main():
    csv_path = "results/benchmarks/simplex_benchmark.csv"
    figures_dir = "results/figures"
    os.makedirs(figures_dir, exist_ok=True)

    data = {}
    with open(csv_path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            m = row["model"]
            fmt = row["format"]
            if m not in data:
                data[m] = {}
            data[m][fmt] = {
                "mem_kb": float(row["memory_bytes"]) / 1024.0,
                "prc_mean": float(row["pricing_mean_ms"]),
                "prc_std": float(row["pricing_std_ms"]),
                "tot_mean": float(row["total_mean_ms"]),
                "tot_std": float(row["total_std_ms"]),
                "iters": int(row["total_iter"])
            }

    models = ["E_coli_core", "AraGEM"]
    x = np.arange(len(models))
    width = 0.34

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5.2), dpi=300)
    color_dense = "#d62728"
    color_csc = "#2ca02c"

    prc_dense = [data[m]["Dense"]["prc_mean"] for m in models]
    prc_dense_std = [data[m]["Dense"]["prc_std"] for m in models]
    prc_csc = [data[m]["CSC"]["prc_mean"] for m in models]
    prc_csc_std = [data[m]["CSC"]["prc_std"] for m in models]

    rects1 = ax1.bar(x - width/2, prc_dense, width, yerr=prc_dense_std, capsize=4,
                     label="Matriz Densa", color=color_dense, edgecolor="black", alpha=0.85)
    rects2 = ax1.bar(x + width/2, prc_csc, width, yerr=prc_csc_std, capsize=4,
                     label="Formato CSC", color=color_csc, edgecolor="black", alpha=0.85)

    ax1.set_yscale("log")
    ax1.set_ylabel("Tiempo Acumulado de Pricing (ms - Escala Log)", fontsize=10)
    sp_prc_ecoli = prc_dense[0] / prc_csc[0]
    sp_prc_aragem = prc_dense[1] / prc_csc[1]
    ax1.set_title(f"Rendimiento en Fase de Pricing ($\\pi^T S$)\nSpeedup: {sp_prc_ecoli:.2f}x (E. coli) vs. {sp_prc_aragem:.1f}x (AraGEM)", fontsize=11, fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels([f"{m}\n({data[m]['CSC']['iters']} iter)" for m in models], fontsize=10, fontweight="bold")
    ax1.legend()
    ax1.grid(axis="y", linestyle="--", alpha=0.4)
    ax1.set_ylim(0.01, max(prc_dense) * 8)

    for rect, std in zip(rects1, prc_dense_std):
        h = rect.get_height()
        ax1.text(rect.get_x() + rect.get_width()/2., (h + std) * 1.15, f"{h:.2f} ms",
                 ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    for rect, std in zip(rects2, prc_csc_std):
        h = rect.get_height()
        ax1.text(rect.get_x() + rect.get_width()/2., (h + std) * 1.15, f"{h:.3f} ms",
                 ha="center", va="bottom", fontsize=8.5, fontweight="bold")

    tot_dense = [data[m]["Dense"]["tot_mean"] for m in models]
    tot_dense_std = [data[m]["Dense"]["tot_std"] for m in models]
    tot_csc = [data[m]["CSC"]["tot_mean"] for m in models]
    tot_csc_std = [data[m]["CSC"]["tot_std"] for m in models]

    rects3 = ax2.bar(x - width/2, tot_dense, width, yerr=tot_dense_std, capsize=4,
                     label="Matriz Densa", color=color_dense, edgecolor="black", alpha=0.85)
    rects4 = ax2.bar(x + width/2, tot_csc, width, yerr=tot_csc_std, capsize=4,
                     label="Formato CSC", color=color_csc, edgecolor="black", alpha=0.85)

    ax2.set_yscale("log")
    ax2.set_ylabel("Tiempo Total de Resolución Simplex (ms - Escala Log)", fontsize=10)
    sp_ecoli = tot_dense[0] / tot_csc[0]
    sp_aragem = tot_dense[1] / tot_csc[1]
    ax2.set_title(f"Tiempo Total del Solver Simplex Revisado (Dos Fases)\nSpeedup Total: {sp_ecoli:.2f}x (E. coli) vs. {sp_aragem:.2f}x (AraGEM)", fontsize=11, fontweight="bold")
    ax2.set_xticks(x)
    ax2.set_xticklabels([f"{m}\n({data[m]['CSC']['iters']} iter)" for m in models], fontsize=10, fontweight="bold")
    ax2.legend()
    ax2.grid(axis="y", linestyle="--", alpha=0.4)
    ax2.set_ylim(0.05, max(tot_dense) * 8)

    for rect, std in zip(rects3, tot_dense_std):
        h = rect.get_height()
        ax2.text(rect.get_x() + rect.get_width()/2., (h + std) * 1.15, f"{h:.2f} ms",
                 ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    for rect, std in zip(rects4, tot_csc_std):
        h = rect.get_height()
        ax2.text(rect.get_x() + rect.get_width()/2., (h + std) * 1.15, f"{h:.2f} ms",
                 ha="center", va="bottom", fontsize=8.5, fontweight="bold")

    plt.suptitle("Evaluación Estadística del Motor Simplex en C (Media ± DE): E. coli (Control) vs. AraGEM", fontsize=12.5, fontweight="bold", y=0.98)
    plt.tight_layout(rect=[0, 0, 1, 0.93])

    out_path = os.path.join(figures_dir, "simplex_solver_benchmark.png")
    plt.savefig(out_path)
    plt.close()
    print(f"[+] Gráfico estadístico del Solver guardado en: {out_path}")

if __name__ == "__main__":
    main()
