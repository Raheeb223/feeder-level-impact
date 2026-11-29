"""Short-circuit data at the garage DT (11 kV terminal) and at the garage PCC (LV) from the OpenDSS
feeder model. Also exports the LV-line and DT data used by the Simscape garage model
(code/simulink/run_pq_v2.m). Output: results/v2/garage_pcc.json"""
import json, math, os, sys
import numpy as np
import opendssdirect as dss
from feeder_dss import Feeder, ROOT
import params_v2 as PV


def zsc(bus):
    dss.Circuit.SetActiveBus(bus)
    dss.Bus.ZscRefresh()
    z1 = dss.Bus.Zsc1()            # ohm, positive sequence
    return complex(z1[0], z1[1])


def main(root=ROOT, **ov):
    F = Feeder(root, **ov)
    F.set_base(0.0)
    dss.Solution.Solve()
    hv = f"b{F.dts[F.ig]['bus']}"
    z_hv = zsc(hv)
    S_hv = (11e3) ** 2 / abs(z_hv)
    d = F.dts[F.ig]
    kva = float(d["kVA"]); Z = float(d["Zpct"]); Rpct = float(d["CuL_W"]) / (kva * 1e3) * 100
    Xpct = math.sqrt(Z ** 2 - Rpct ** 2)
    # LV line: positive-sequence parameters of the 4-wire geometry (phases), per km
    dss.Lines.Name("lvg")
    Lkm = dss.Lines.Length()
    zm = np.array(dss.Lines.RMatrix()).reshape(4, 4) + 1j * np.array(dss.Lines.XMatrix()).reshape(4, 4)
    # Kron-reduced 3x3 (neutral eliminated) -> sequence impedance, for information
    zr = zm[:3, :3] - np.outer(zm[:3, 3], zm[3, :3]) / zm[3, 3]
    a = np.exp(2j * np.pi / 3); A = np.array([[1, 1, 1], [1, a * a, a], [1, a, a * a]])
    zs = np.linalg.inv(A) @ zr @ A
    z_self = zm[0, 0]; z_mut = np.mean([zm[0, 1], zm[0, 2], zm[1, 2]])
    # Simscape uses uncoupled R-L branches for the three phases and the neutral; we give each the
    # positive-sequence (self - mutual) impedance of the explicit 4-wire geometry.
    z_br = (z_self - z_mut) * Lkm
    Vlv = PV.v("V_LL_lv") * 1e3
    z_pcc = z_hv * (Vlv / 11e3) ** 2 + (Rpct + 1j * Xpct) / 100 * Vlv ** 2 / (kva * 1e3) + z_br
    Isc_pcc = Vlv / math.sqrt(3) / abs(z_pcc)
    res = dict(dt_name=d["name"], dt_kVA=kva, dt_Zpct=Z, dt_Rpct=Rpct, dt_Xpct=Xpct,
               dt_NLL_W=float(d["NLL_W"]), dt_imag_pct=float(d["imag_pct"]),
               dist_m=F.garage_dist_m, z_hv_ohm=[z_hv.real, z_hv.imag], Ssc_hv_MVA=S_hv / 1e6,
               XR_hv=z_hv.imag / z_hv.real, Ssc11_bus_MVA=F.Ssc11_MVA,
               lv_len_m=Lkm * 1e3, lv_branch_R_ohm=z_br.real, lv_branch_L_H=z_br.imag / (2 * math.pi * 50),
               lv_z1_ohm_km=[zs[1, 1].real, zs[1, 1].imag], lv_z0_ohm_km=[zs[0, 0].real, zs[0, 0].imag],
               Isc_pcc_A=Isc_pcc, z_pcc_ohm=[z_pcc.real, z_pcc.imag])
    out = os.path.join(root, "results", "v2"); os.makedirs(out, exist_ok=True)
    json.dump(res, open(os.path.join(out, "garage_pcc.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))
    return res


if __name__ == "__main__":
    main()
