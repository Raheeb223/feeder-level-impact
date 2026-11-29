"""Single source of truth for the v2 model (feeder, garage, ML, scheduling).

Every parameter is a P(value, unit, status, source, note) entry. Status is one of:
  GIS          - DPDC public GIS record (data/raw_dpdc)
  Published    - official report, standard or datasheet (cited key in `source`)
  Calculated   - derived from GIS/Published values (formula in `note`)
  Measured     - the author's single-vehicle road test
  Simulated    - output of a model in this study
  Assumption   - engineering estimate; varied in the sensitivity analysis where marked
write_table() exports results/v2/parameters.csv, which feeds the paper's parameter table.
"""
import csv, os
from dataclasses import dataclass, field


@dataclass
class P:
    value: object
    unit: str
    status: str
    source: str = ""
    note: str = ""
    sens: tuple = ()         # range explored in the sensitivity analysis (lo, hi), if any


PAR = {}


def add(key, *a, **k):
    PAR[key] = P(*a, **k)


# ---------------- feeder ----------------
add("feeder_id", "40312", "-", "GIS", "DPDCGIS", "Jalkuri 11 kV feeder, Matuail 33/11 kV substation, selected by the stated criteria")
add("E_import_FY23", 14217607, "kWh/yr", "Published", "DPDC2023ES", "feeder import FY2022-23, Table 34")
add("E_sold_FY23", 12807373, "kWh/yr", "Published", "DPDC2023ES", "feeder sales FY2022-23 (total loss 9.92 %)")
add("E_import_Jul_Oct23", 10375205, "kWh/4 mo", "Published", "DPDC2023ES", "feeder import July-Oct 2023 (Table 33); used as the high-load sensitivity")
add("pf_load", 0.90, "-", "Published", "DPDC2023ES", "average power factor at the billing point (Table 2)")
add("V_LL_mv", 11.0, "kV", "Published", "DPDC2023ES", "")
add("V_LL_lv", 0.415, "kV", "Calculated", "DPDCGIS", "from the GIS LV current rating 278.24 A of a 200 kVA DT")
add("Vsub_pu", 1.00, "pu", "Assumption", "", "11 kV bus voltage held by the 33/11 kV OLTC", sens=(1.00, 1.05))
add("S_sub_MVA", 28.0, "MVA", "Published", "DPDC2023ES", "Matuail T-1/T-2 20/28 MVA (Table 28); one unit supplies the feeder")
add("Z_sub_pct", 10.0, "%", "Published", "IEC60076-5", "minimum short-circuit impedance for 25-40 MVA units", sens=(8.0, 12.0))
add("XR_sub", 20.0, "-", "Assumption", "", "X/R of the 33/11 kV transformer")
add("Ssc33_MVA", 1000.0, "MVA", "Assumption", "", "33 kV fault level at Matuail", sens=(500.0, 2000.0))
add("cond_mv", "ACSR Dog", "-", "Assumption", "DPDC2020TENDER", "DPDC procures ACSR Dog/Gopher/Wolf for distribution lines; Dog assumed for the whole 11 kV route")
add("dog_R20", 0.2733, "ohm/km", "Published", "APARACSR", "BS 215-2, 6/4.72 + 7/1.57 mm")
add("dog_d_mm", 14.15, "mm", "Published", "APARACSR", "")
add("dog_amp", 285, "A", "Published", "APARACSR", "current rating (catalogue, higher of the two listed values)")
add("alpha_al", 0.00403, "1/K", "Published", "IEC60889", "temperature coefficient of hard-drawn aluminium")
add("T_cond", 50.0, "degC", "Assumption", "", "conductor temperature for R(T)")
add("mv_spacing_m", (0.0, 0.75, 1.5), "m", "Assumption", "", "horizontal cross-arm positions of the three phases", sens=(0.5, 1.0))
add("mv_height_m", 9.0, "m", "Assumption", "", "conductor height")
add("rho_earth", 100.0, "ohm m", "Assumption", "", "earth resistivity (Carson)")
add("route_factor", 1.0, "-", "Assumption", "", "line length / MST length along GIS poles", sens=(0.8, 1.25))
add("alloc", "kVA", "-", "Published", "Kersting2017", "load allocation to DTs proportional to DT kVA; consumer-count allocation in the sensitivity")
add("dt_imag_pct", 1.6, "%", "GIS", "DPDCGIS", "magnetising current of 200 kVA DTs")
# ---------------- garage DT and LV ----------------
add("garage_dt_rule", "farthest 200 kVA", "-", "Assumption", "", "the garage DT is the 200 kVA DT with the largest electrical distance; near/median DTs in the sensitivity")
add("dt_dTO_R", 50.0, "K", "GIS", "DPDCGIS", "rated top-oil rise (nameplate field TemperatureRisingOil)")
add("dt_dW_R", 55.0, "K", "GIS", "DPDCGIS", "rated average winding rise (nameplate field TemperatureRisingWDG)")
add("dt_dH_R", 15.0, "K", "Calculated", "IEEEC5791", "hot-spot over top oil = (55 K winding + 10 K hot-spot allowance) - 50 K oil")
add("dt_life_ref_C", 110.0, "degC", "Published", "IEEEC5791", "ageing reference; 95 degC (non-upgraded paper of 55 degC-rise units) in the sensitivity", sens=(95.0, 110.0))
add("dt_n", 0.8, "-", "Published", "IEEEC5791", "ONAN exponent")
add("dt_m", 0.8, "-", "Published", "IEEEC5791", "ONAN exponent")
add("dt_tauTO_h", 3.0, "h", "Assumption", "", "top-oil time constant", sens=(2.0, 4.0))
add("dt_tauW_h", 4 / 60, "h", "Assumption", "", "winding time constant")
add("dt_life_h", 180000, "h", "Published", "IEEEC5791", "normal insulation life")
add("dt_PEC_R", 0.10, "pu", "Assumption", "IEEEC57110", "winding eddy loss at rated / I2R loss", sens=(0.05, 0.15))
add("dt_POSL_R", 0.05, "pu", "Assumption", "IEEEC57110", "other stray loss at rated / I2R loss")
add("dt_preload", "feeder", "-", "Assumption", "", "garage-DT base loading: kVA-allocated feeder load; 80 % and 100 % peak utilisation as stress cases")
add("lv_cond", "AAC Wasp (insulated)", "-", "Assumption", "DPDC2020TENDER", "LV overhead conductor procured by DPDC")
add("wasp_R20", 0.2702, "ohm/km", "Published", "APARAAC", "BS 215-1, 7/4.39 mm")
add("wasp_d_mm", 13.17, "mm", "Published", "APARAAC", "")
add("lv_spacing_m", 0.30, "m", "Assumption", "", "vertical spacing of the four LV wires")
add("lv_len_m", 150.0, "m", "Assumption", "", "LV route from the DT to the garage", sens=(50.0, 300.0))
add("Rg_dt", 1.0, "ohm", "Assumption", "", "DT neutral earthing resistance")
add("Rg_garage", 10.0, "ohm", "Assumption", "", "garage neutral re-earthing resistance")
add("lv_unbalance", (0.36, 0.33, 0.31), "-", "Assumption", "", "phase shares of the other LV customers' load on the garage DT", sens=(0.0, 0.10))
add("V_nom_lv", 230.0, "V", "Published", "IEC60038", "nominal phase-neutral voltage of the 230/400 V system used in Bangladesh")
add("Vmin_lv", 0.90, "pu of 230 V", "Published", "IEC60038", "supply-voltage range 230 V +-10 %")
add("Vmax_lv", 1.10, "pu of 230 V", "Published", "IEC60038", "")


def write_table(root):
    out = os.path.join(root, "results", "v2"); os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "parameters.csv"), "w", newline="", encoding="utf8") as f:
        w = csv.writer(f)
        w.writerow(["key", "value", "unit", "status", "source", "note", "sens_lo", "sens_hi"])
        for k, p in PAR.items():
            lo, hi = (p.sens + ("", ""))[:2] if p.sens else ("", "")
            w.writerow([k, p.value, p.unit, p.status, p.source, p.note, lo, hi])


def v(key):
    return PAR[key].value
