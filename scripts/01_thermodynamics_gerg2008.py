"""Step 1: Reproduce Table 1 (GERG-2008 thermodynamic properties of NG/H2 blends)."""
import pandas as pd
from common import RESULTS_DIR, get_blend_composition, evaluate_gerg2008_properties

SCENARIOS = [
    ("Pure NG", 0.00),
    ("Current Standard", 0.02),
    ("Intermediate", 0.10),
    ("Density Limit", 0.1392),
    ("Future Target", 0.20),
]


def main():
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, h2_frac in SCENARIOS:
        props = evaluate_gerg2008_properties(get_blend_composition(h2_frac))
        d = props["relative_density"]
        wi = props["wobbe_index_MJ_Sm3"]
        if d < 0.555:
            status = "Non-Compliant (d < 0.555)"
        elif abs(h2_frac - 0.1392) < 1e-6:
            status = "Active Boundary (d >= 0.555)"
        else:
            status = "Fully Compliant"
        rows.append({
            "Blend_Scenario": name,
            "H2_vol_pct": round(h2_frac * 100.0, 2),
            "Density_kg_m3": round(props["density_kg_m3"], 4),
            "Relative_Density_d": round(d, 4),
            "HHV_MJ_Sm3": round(props["hhv_MJ_Sm3"], 2),
            "Wobbe_Index_MJ_Sm3": round(wi, 2),
            "Molar_Mass_g_mol": round(props["molar_mass_g_mol"], 2),
            "Compressibility_Z": round(props["compressibility_Z"], 5),
            "Viscosity_uPa_s": round(props["viscosity_Pa_s"] * 1e6, 3),
            "Regulatory_Compliance": status,
        })

    df = pd.DataFrame(rows)
    out_csv = RESULTS_DIR / "table1_thermodynamics.csv"
    df.to_csv(out_csv, index=False)
    print(df.to_string(index=False))
    print(f"\nSaved Table 1 results to: {out_csv}")


if __name__ == "__main__":
    main()
