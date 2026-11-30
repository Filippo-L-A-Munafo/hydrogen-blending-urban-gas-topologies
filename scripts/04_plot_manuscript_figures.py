"""Step 4: Generate reproducible 300 DPI summary figures from data/ and results/."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from common import DATA_DIR, RESULTS_DIR, FIGURES_DIR

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.grid": True,
    "grid.alpha": 0.3,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})


def plot_r2_anonymized_topology():
    nodes = pd.read_csv(DATA_DIR / "region_2" / "nodes.csv", sep=";")
    pipes = pd.read_csv(DATA_DIR / "region_2" / "pipelines.csv", sep=";")
    pos = {int(r["node_index"]): (float(r["x_rel_m"]), float(r["y_rel_m"])) for _, r in nodes.iterrows()}

    fig, ax = plt.subplots(figsize=(7.5, 9.0))
    for _, row in pipes.iterrows():
        u, v = int(row["inlet_index"]), int(row["outlet_index"])
        if u in pos and v in pos:
            d_mm = float(row["diameter_m"]) * 1000.0
            color = "#1f78b4" if d_mm >= 140 else "#ff7f00"
            lw = 2.4 if d_mm >= 140 else 1.5
            ax.plot([pos[u][0], pos[v][0]], [pos[u][1], pos[v][1]], color=color, lw=lw, zorder=1)

    for nid, (x, y) in pos.items():
        if nid == 23:
            ax.scatter(x, y, s=90, marker="s", color="#d62728", zorder=4, label="PRS 2 Inlet (Node 23)")
        else:
            ax.scatter(x, y, s=16, color="#1f77b4", zorder=3)
        ax.annotate(str(nid), (x, y), xytext=(3, 3), textcoords="offset points", fontsize=6.5, color="#333333")

    ax.set_xlabel("Relative Easting X from District Centroid (m)")
    ax.set_ylabel("Relative Northing Y from District Centroid (m)")
    ax.set_aspect("equal", adjustable="datalim")
    ax.legend(loc="lower right", frameon=True)
    fig.savefig(FIGURES_DIR / "Fig2_R2_Anonymized_Layout.png")
    plt.close(fig)


def plot_r1_altimetric_profile():
    nodes = pd.read_csv(DATA_DIR / "region_1" / "nodes.csv", sep=";")
    pipes = pd.read_csv(DATA_DIR / "region_1" / "pipelines.csv", sep=";")
    alt = {int(r["node_index"]): float(r["altitude_m"]) for _, r in nodes.iterrows()}
    plen = {(int(r["inlet_index"]), int(r["outlet_index"])): float(r["length_m"]) for _, r in pipes.iterrows()}

    # Main ascending trunk: 1 -> 2 -> 3 -> 4 -> 5 -> 6 -> 9 -> 12 -> 13 -> 14 -> 15 -> 16 -> 17 -> 18
    path = [1, 2, 3, 4, 5, 6, 9, 12, 13, 14, 15, 16, 17, 18]
    dist = [0.0]
    for u, v in zip(path[:-1], path[1:]):
        L = plen.get((u, v), plen.get((v, u), 0.0))
        dist.append(dist[-1] + L)
    z = np.array([alt[n] for n in path])
    dz = z - z[0]

    g = 9.80665
    hydro_ng = 0.7757 * g * dz
    hydro_h2 = 0.6791 * g * dz
    relief = hydro_ng - hydro_h2

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 6.2), sharex=True)
    ax1.plot(dist, z, "-o", color="#8c564b", lw=2.0, ms=4, label="Pipeline Elevation Profile z(s)")
    ax1.fill_between(dist, z.min() - 2, z, color="#d7c4bc", alpha=0.35)
    ax1.set_ylabel("Elevation a.s.l. (m)")
    ax1.legend(loc="lower right")

    ax2.plot(dist, hydro_ng, "--", color="#1f77b4", lw=2.0, label="Hydrostatic Column Weight (100% NG)")
    ax2.plot(dist, hydro_h2, "-", color="#e377c2", lw=2.0, label="Hydrostatic Column Weight (13.92% H2)")
    ax2.plot(dist, relief, "-", color="#2ca02c", lw=2.2, label="Net Hydrostatic Relief (ΔP_relief)")
    ax2.fill_between(dist, 0, relief, color="#98df8a", alpha=0.35)
    ax2.set_xlabel("Cumulative Pipeline Distance from Supply Cabin (m)")
    ax2.set_ylabel("Pressure Difference (Pa)")
    ax2.legend(loc="upper left")
    fig.savefig(FIGURES_DIR / "Fig3_R1_Altimetric_Profile.png")
    plt.close(fig)


def plot_diurnal_pressures():
    hourly_dir = RESULTS_DIR / "hourly"
    seasons = ["winter", "spring", "summer", "autumn"]
    colors = {"winter": "#1f77b4", "spring": "#2ca02c", "summer": "#d62728", "autumn": "#ff7f0e"}

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 4.6))
    for s in seasons:
        df1_ng = pd.read_csv(hourly_dir / f"r1_{s}_00pct_pressure_pa.csv", index_col="hour")
        df1_h2 = pd.read_csv(hourly_dir / f"r1_{s}_1392pct_pressure_pa.csv", index_col="hour")
        hrs = [h[:5] for h in df1_ng.index]
        ax1.plot(hrs, df1_ng["node_2"] - 101325.0, "--", color=colors[s], alpha=0.75, label=f"{s.capitalize()} (NG)")
        ax1.plot(hrs, df1_h2["node_2"] - 101325.0, "-", color=colors[s], lw=2.0, label=f"{s.capitalize()} (H2)")

        df2_ng = pd.read_csv(hourly_dir / f"r2_{s}_00pct_pressure_pa.csv", index_col="hour")
        df2_h2 = pd.read_csv(hourly_dir / f"r2_{s}_1392pct_pressure_pa.csv", index_col="hour")
        ax2.plot(hrs, df2_ng["node_28"] - 101325.0, "--", color=colors[s], alpha=0.75, label=f"{s.capitalize()} (NG)")
        ax2.plot(hrs, df2_h2["node_28"] - 101325.0, "-", color=colors[s], lw=2.0, label=f"{s.capitalize()} (H2)")

    for ax, title in [(ax1, "(a) Region 1 (Tree) — Node 2 Gauge Pressure"), (ax2, "(b) Region 2 (Ring) — Node 28 Gauge Pressure")]:
        ax.set_title(title, fontweight="bold")
        ax.set_xlabel("Hour of Day")
        ax.set_ylabel("Gauge Pressure (Pa)")
        ax.set_xticks(range(0, 24, 4))
        ax.legend(ncol=2, fontsize=7.5, loc="lower left")

    fig.savefig(FIGURES_DIR / "Fig5_Diurnal_Pressure_Dynamics.png")
    plt.close(fig)


def main():
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    plot_r2_anonymized_topology()
    plot_r1_altimetric_profile()
    plot_diurnal_pressures()
    print(f"Generated reproducible verification figures in: {FIGURES_DIR}")


if __name__ == "__main__":
    main()
