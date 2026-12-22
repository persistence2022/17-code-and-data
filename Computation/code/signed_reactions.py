from pathlib import Path

import csv

import json

def extract(results, out):
    identity = "S1_G3_H3_D4"
    files = [results / "mechanism_depth_profiles.csv", results / "equilibrium_channel_balances.csv"]

    def select(path):
        with path.open(encoding="utf-8-sig", newline="") as stream:
            return [row for row in csv.DictReader(stream)
                    if row["path_id"] == identity and float(row["path_s"]) == 1.0]

    raw, balances = map(select, files)
    assert len(raw) == 160 and len(balances) == 1
    rows = [{key: float(value) for key, value in r.items() if key != "path_id"} for r in raw]
    rows.sort(key=lambda r: r["z_m"])
    b = {key: float(value) for key, value in balances[0].items() if key != "path_id"}
    length = rows[0]["z_m"] / rows[0]["z_over_L"]
    crossings = []
    for a, c in zip(rows, rows[1:]):
        if a["p_N_per_m"] * c["p_N_per_m"] < 0:
            z = a["z_m"] - a["p_N_per_m"] * (c["z_m"] - a["z_m"]) / (c["p_N_per_m"] - a["p_N_per_m"])
            crossings.append({"z_m": z, "z_over_L": z / length,
                              "method": "linear interpolation between adjacent quadrature points"})
    samples = []
    for fraction in [.05, .17, .29, .41, .53, .65, .77, .89, .97]:
        row = min(rows, key=lambda r: abs(r["z_over_L"] - fraction))
        samples.append({"requested_z_over_L": fraction, "z_m": row["z_m"],
                        "z_over_L": row["z_over_L"], "physical_soil_force_N_per_m": -row["p_N_per_m"]})
    weights = [.34785484513745385, .6521451548625461, .6521451548625461, .34785484513745385]
    element_length = length / 40
    integral = sum(r["p_N_per_m"] * weights[i % 4] * element_length / 2 for i, r in enumerate(rows))
    integral_error = abs(integral - b["integral_p_N"]) / abs(b["integral_p_N"])
    assert integral_error < 1e-12
    data = {
        "path_id": identity, "path_s": 1.0, "L_m": length, "D_m": rows[0]["D_actual_m"],
        "H_N": b["H_N"], "h_m": rows[0]["h_m"], "profiles": rows, "arrow_samples": samples,
        "zero_crossings": crossings, "balance": b,
        "physical_force_MN": {"applied": b["H_N"] / 1e6, "distributed_soil": -b["integral_p_N"] / 1e6, "base_soil": -b["Hb_N"] / 1e6},
        "physical_moment_GNm": {"applied": b["Mext_Nm"] / 1e9,
                                "soil_total": -(b["integral_zp_Nm"] + b["integral_m_Nm"] + b["toe_force_moment_Nm"] + b["Mb_Nm"]) / 1e9},

        "representation": "Physical soil force arrows equal the negative of residual reaction variables. Profile lines retain every quadrature sample. Arrow lengths are proportional to distributed force per depth. Head and base concentrated forces use a separate arrow scale."
    }
    out.mkdir(parents=True, exist_ok=True)
    (out / "plotting_data.json").write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    for filename, selected in [("profiles.csv", raw), ("balance.csv", balances)]:
        with (out / filename).open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(selected[0]))
            writer.writeheader()
            writer.writerows(selected)
    return data

root=Path(__file__).resolve().parents[1]
extract(root/'results/core/formal',root/'results/signed_reactions')
