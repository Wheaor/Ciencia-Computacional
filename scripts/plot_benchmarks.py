import csv
import os
import matplotlib.pyplot as plt
import numpy as np

def main():
    csv_path = "results/benchmarks/preliminary_benchmark.csv"
    figures_dir = "results/figures"
    os.makedirs(figures_dir, exist_ok=True)

    formats = []
    mem_bytes = []
    time_ms = []
    time_us_op = []

    with open(csv_path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            formats.append(row["format"])
            mem_bytes.append(float(row["memory_bytes"]))
            time_ms.append(float(row["matvec_5000_ms"]))
            time_us_op.append(float(row["time_per_op_us"]))

    mem_kb = [b / 1024.0 for b in mem_bytes]
    mem_ratio = mem_bytes[0] / mem_bytes[1]
    speedup = time_ms[0] / time_ms[1]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 5), dpi=300)
    colors = ["#d62728", "#2ca02c"]

    # Panel 1: Huella de Memoria (Escala Logarítmica para apreciar los órdenes de magnitud)
    bars1 = ax1.bar(formats, mem_kb, color=colors, width=0.5, edgecolor="black", alpha=0.85)
    ax1.set_yscale("log")
    ax1.set_title(f"Huella de Memoria en RAM (Escala Log)\nCompresión: {mem_ratio:.1f}x menos memoria", fontsize=11, fontweight="bold")
    ax1.set_ylabel("Memoria Reservada (KB - Escala Log)", fontsize=10)
    ax1.grid(axis="y", linestyle="--", alpha=0.4)
    ax1.set_ylim(10, max(mem_kb) * 5)

    labels_mem = [f"{mem_bytes[0]/(1024*1024):.2f} MB\n({int(mem_bytes[0]):,} B)",
                  f"{mem_kb[1]:.2f} KB\n({int(mem_bytes[1]):,} B)"]
    for bar, label in zip(bars1, labels_mem):
        yval = bar.get_height()
        ax1.text(bar.get_x() + bar.get_width()/2.0, yval * 1.15, label,
                 ha="center", va="bottom", fontsize=9, fontweight="bold")

    # Panel 2: Tiempo de Ejecución (5000 operaciones S*v)
    bars2 = ax2.bar(formats, time_ms, color=colors, width=0.5, edgecolor="black", alpha=0.85)
    ax2.set_yscale("log")
    ax2.set_title(f"Tiempo de Cómputo (5.000 op. S·v)\nSpeedup Empírico: {speedup:.2f}x más rápido", fontsize=11, fontweight="bold")
    ax2.set_ylabel("Tiempo Total en C (ms - Escala Log)", fontsize=10)
    ax2.grid(axis="y", linestyle="--", alpha=0.4)
    ax2.set_ylim(1, max(time_ms) * 5)

    labels_time = [f"{time_ms[0]:.1f} ms\n({time_us_op[0]:.1f} µs/op)",
                   f"{time_ms[1]:.2f} ms\n({time_us_op[1]:.2f} µs/op)"]
    for bar, label in zip(bars2, labels_time):
        yval = bar.get_height()
        ax2.text(bar.get_x() + bar.get_width()/2.0, yval * 1.15, label,
                 ha="center", va="bottom", fontsize=9, fontweight="bold")

    plt.suptitle("Evaluación Preliminar en C (GCC -O3): Representación Densa vs. CSC en AraGEM", fontsize=13, fontweight="bold", y=0.98)
    plt.tight_layout(rect=[0, 0, 1, 0.93])

    out_path = os.path.join(figures_dir, "preliminary_benchmark_comparison.png")
    plt.savefig(out_path)
    plt.close()
    print(f"[+] Gráfico comparativo generado con éxito en: {out_path}")

if __name__ == "__main__":
    main()
