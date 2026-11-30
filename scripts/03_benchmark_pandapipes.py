"""Step 3: Multi-solver ASME V&V 20 cross-validation (GasNetSim vs. Pandapipes v0.14.0)."""
import numpy as np
import pandas as pd
import pandapipes as pp
from common import (
    DATA_DIR,
    RESULTS_DIR,
    T_STD_K,
    P_STD_PA,
    P_INLET_GAUGE_PA,
    H2_STATUTORY_LIMIT,
    gns,
    RobustNewtonSolver,
    get_blend_composition,
    evaluate_gerg2008_properties,
)


def run_benchmark_region(label, rdir, ref_node_id, roughness_mm=0.045):
    comp = get_blend_composition(H2_STATUTORY_LIMIT)
    props_std = evaluate_gerg2008_properties(comp, p_pa=P_STD_PA, t_k=T_STD_K)
    props_op = evaluate_gerg2008_properties(comp, p_pa=P_STD_PA + P_INLET_GAUGE_PA, t_k=T_STD_K)

    # Load winter peak hour (20:00:00)
    df_dem = pd.read_csv(rdir / "demand_winter_mw.csv", index_col="hour")
    peak_loads = df_dem.loc["20:00:00"] if "20:00:00" in df_dem.index else df_dem.iloc[20]
    node_map = {col: int(col.split("_")[1]) for col in df_dem.columns if col.startswith("node_")}

    # 1. GasNetSim primary run
    solver = RobustNewtonSolver(underrelaxation_factor=2.0)
    net_gns = gns.create_network_from_folder(rdir, conversion_factor=3600, base_composition=comp)
    for col, mw in peak_loads.items():
        nid = node_map.get(col)
        if nid in net_gns.nodes and nid != ref_node_id:
            net_gns.nodes[nid].energy_flow = float(mw)
    res_gns = net_gns.simulation(solver=solver, underrelaxation_factor=2.0, tol=0.01)

    # 2. Pandapipes independent reference run
    df_nodes = pd.read_csv(rdir / "nodes.csv", sep=";")
    df_pipes = pd.read_csv(rdir / "pipelines.csv", sep=";")

    pnet = pp.create_empty_network(fluid="hgas")
    # Override fluid constant properties at operating conditions to match GERG-2008 blend
    pnet.fluid.add_property("density", pp.FluidPropertyConstant(props_op["density_kg_m3"]), overwrite=True)
    pnet.fluid.add_property("viscosity", pp.FluidPropertyConstant(props_op["viscosity_Pa_s"]), overwrite=True)

    j_map = {}
    for _, row in df_nodes.iterrows():
        nid = int(row["node_index"])
        z_m = float(row["altitude_m"])
        j_map[nid] = pp.create_junction(
            pnet, pn_bar=0.3, tfluid_k=T_STD_K, height_m=z_m, name=f"node_{nid}"
        )

    pp.create_ext_grid(pnet, junction=j_map[ref_node_id], p_bar=0.3, t_k=T_STD_K, name="PRS2_Inlet")

    # Convert nodal thermal demand (MW) -> mass flow rate (kg/s) via GERG-2008 HHV and std density
    hhv_mj_sm3 = props_std["hhv_MJ_Sm3"]
    rho_std = props_std["density_kg_m3"]
    for col, mw in peak_loads.items():
        nid = node_map.get(col)
        if nid in j_map and nid != ref_node_id and float(mw) > 0.0:
            q_sm3_s = float(mw) / hhv_mj_sm3
            m_dot_kg_s = q_sm3_s * rho_std
            pp.create_sink(pnet, junction=j_map[nid], mdot_kg_per_s=m_dot_kg_s, name=f"sink_{nid}")

    for _, row in df_pipes.iterrows():
        u = int(row["inlet_index"])
        v = int(row["outlet_index"])
        pp.create_pipe_from_parameters(
            pnet,
            from_junction=j_map[u],
            to_junction=j_map[v],
            length_km=float(row["length_m"]) / 1000.0,
            inner_diameter_mm=float(row["diameter_m"]) * 1000.0,
            k_mm=roughness_mm,
        )

    pp.pipeflow(pnet, friction_model="colebrook", mode="hydraulics")

    # 3. Compute ASME V&V 20 nodal discrepancy metrics (absolute pressures in Pa)
    # Note: GasNetSim stores nodal pressures in absolute Pa (already includes P_std = 101,325 Pa),
    # whereas Pandapipes res_junction["p_bar"] is gauge pressure in bar.
    node_ids = sorted(j_map.keys())
    p_gns_abs = np.array([float(res_gns.nodes[n].pressure) for n in node_ids])
    p_pp_abs = np.array([float(pnet.res_junction.loc[j_map[n], "p_bar"]) * 1e5 + P_STD_PA for n in node_ids])

    diff = p_pp_abs - p_gns_abs
    mae = float(np.mean(np.abs(diff)))
    mae_pct = float(np.mean(np.abs(diff) / p_gns_abs) * 100.0)
    rmse = float(np.sqrt(np.mean(diff ** 2)))
    mbe = float(np.mean(diff))
    max_abs = float(np.max(np.abs(diff)))
    max_node = node_ids[int(np.argmax(np.abs(diff)))]

    return {
        "Topology": label,
        "Nodes": len(node_ids),
        "Pipelines": len(df_pipes),
        "MAE_Pa": round(mae, 2),
        "MAE_pct": round(mae_pct, 4),
        "RMSE_Pa": round(rmse, 2),
        "MBE_Pa": round(mbe, 2),
        "Max_Abs_Dev_Pa": round(max_abs, 2),
        "Max_Dev_Node": max_node,
    }


def main():
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    rows = [
        run_benchmark_region("Region 1 (Tree)", DATA_DIR / "region_1", ref_node_id=1),
        run_benchmark_region("Region 2 (Ring)", DATA_DIR / "region_2", ref_node_id=23),
    ]
    df = pd.DataFrame(rows)
    out_csv = RESULTS_DIR / "table3_pandapipes_benchmark.csv"
    df.to_csv(out_csv, index=False)
    print(df.to_string(index=False))
    print(f"\nSaved ASME V&V 20 benchmark to: {out_csv}")


if __name__ == "__main__":
    main()
