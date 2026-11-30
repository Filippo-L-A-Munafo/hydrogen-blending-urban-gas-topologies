"""Step 2: Run 96-hour (4 seasons x 24 h) quasi-dynamic GasNetSim simulations for Region 1 & Region 2."""
import numpy as np
import pandas as pd
from common import (
    DATA_DIR,
    RESULTS_DIR,
    EF_NG_KG_PER_KWHTH,
    H2_STATUTORY_LIMIT,
    gns,
    RobustNewtonSolver,
    get_blend_composition,
    evaluate_gerg2008_properties,
)

SEASONS = ["winter", "spring", "summer", "autumn"]
HHV_H2_MJ_SM3 = 12.74


def run_season(region_dir, demand_csv, h2_frac, ref_node_id, solver):
    comp = get_blend_composition(h2_frac)
    props = evaluate_gerg2008_properties(comp)
    net = gns.create_network_from_folder(region_dir, conversion_factor=3600, base_composition=comp)
    df_dem = pd.read_csv(demand_csv, index_col="hour")

    node_map = {col: int(col.split("_")[1]) for col in df_dem.columns if col.startswith("node_")}
    h2_mass_frac = (h2_frac * 2.01588) / props["molar_mass_g_mol"]
    rho_std = props["density_kg_m3"]

    pressures, pressure_drops, velocities, h2_kgh, total_energy_mw = [], [], [], [], []
    node_ids = sorted(net.nodes.keys())

    for h_idx, hour in enumerate(df_dem.index):
        for col, mw in df_dem.loc[hour].items():
            nid = node_map.get(col)
            if nid in net.nodes and nid != ref_node_id:
                net.nodes[nid].energy_flow = float(mw)

        res = net.simulation(solver=solver, underrelaxation_factor=2.0, tol=0.01, warm_start=(h_idx > 0))
        p_ref = float(res.nodes[ref_node_id].pressure)
        p_vec = [float(res.nodes[n].pressure) for n in node_ids]
        dp_vec = [p_ref - p for p in p_vec]
        v_vec = [abs(float(pipe.flow_velocity)) for pipe in res.pipelines.values()]
        q_tot_sm3h = sum(
            max(0.0, float(n.volumetric_flow) * 3600.0)
            for nid, n in res.nodes.items()
            if nid != ref_node_id and n.volumetric_flow is not None
        )
        e_tot_mw = sum(
            max(0.0, float(n.energy_flow))
            for nid, n in res.nodes.items()
            if nid != ref_node_id and n.energy_flow is not None
        )
        pressures.append(p_vec)
        pressure_drops.append(dp_vec)
        velocities.append(v_vec)
        h2_kgh.append(q_tot_sm3h * rho_std * h2_mass_frac)
        total_energy_mw.append(e_tot_mw)

    return {
        "hours": list(df_dem.index),
        "node_ids": node_ids,
        "pressure_Pa": np.array(pressures),
        "pressure_drop_Pa": np.array(pressure_drops),
        "velocity_m_s": np.array(velocities),
        "h2_mass_kg_h": np.array(h2_kgh),
        "energy_MW": np.array(total_energy_mw),
    }


def main():
    hourly_dir = RESULTS_DIR / "hourly"
    hourly_dir.mkdir(parents=True, exist_ok=True)
    solver = RobustNewtonSolver(underrelaxation_factor=2.0)

    h2_props = evaluate_gerg2008_properties(get_blend_composition(H2_STATUTORY_LIMIT))
    h2_energy_share = (H2_STATUTORY_LIMIT * HHV_H2_MJ_SM3) / h2_props["hhv_MJ_Sm3"]

    regions = [
        ("R1 (Tree)", DATA_DIR / "region_1", 1),
        ("R2 (Ring)", DATA_DIR / "region_2", 23),
    ]

    summary_rows = []
    for label, rdir, ref_id in regions:
        rkey = "r1" if ref_id == 1 else "r2"
        for season in SEASONS:
            dcsv = rdir / f"demand_{season}_mw.csv"
            print(f"Simulating {label} | {season.capitalize()} | 0% NG & 13.92% H2...")
            res_ng = run_season(rdir, dcsv, 0.0, ref_id, solver)
            res_h2 = run_season(rdir, dcsv, H2_STATUTORY_LIMIT, ref_id, solver)

            # Save hourly nodal pressures for reproducibility & plotting
            cols = [f"node_{n}" for n in res_ng["node_ids"]]
            pd.DataFrame(res_ng["pressure_Pa"], index=res_ng["hours"], columns=cols).to_csv(
                hourly_dir / f"{rkey}_{season}_00pct_pressure_pa.csv", index_label="hour"
            )
            pd.DataFrame(res_h2["pressure_Pa"], index=res_h2["hours"], columns=cols).to_csv(
                hourly_dir / f"{rkey}_{season}_1392pct_pressure_pa.csv", index_label="hour"
            )

            daily_h2_kg = float(np.sum(res_h2["h2_mass_kg_h"]))
            daily_mwh = float(np.sum(res_h2["energy_MW"]))
            daily_co2_kg = daily_mwh * 1000.0 * EF_NG_KG_PER_KWHTH * h2_energy_share

            summary_rows.append({
                "Topology": label,
                "Season": season.capitalize(),
                "Max_DP_NG_Pa": round(float(np.max(res_ng["pressure_drop_Pa"])), 2),
                "Max_DP_H2_Pa": round(float(np.max(res_h2["pressure_drop_Pa"])), 2),
                "Max_Velocity_NG_m_s": round(float(np.max(res_ng["velocity_m_s"])), 3),
                "Max_Velocity_H2_m_s": round(float(np.max(res_h2["velocity_m_s"])), 3),
                "Daily_H2_Demand_kg": round(daily_h2_kg, 2),
                "Daily_Avoided_CO2_kg": round(daily_co2_kg, 2),
            })

    df_sum = pd.DataFrame(summary_rows)
    out_csv = RESULTS_DIR / "table2_seasonal_summary.csv"
    df_sum.to_csv(out_csv, index=False)
    print("\n" + df_sum.to_string(index=False))
    print(f"\nSaved seasonal summary to: {out_csv}")


if __name__ == "__main__":
    main()
