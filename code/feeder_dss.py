"""OpenDSS model of the GIS-parameterised Jalkuri 11 kV feeder with an explicit 3-phase 4-wire LV
circuit from the garage DT to a 10-vehicle E3W garage.

Fundamental-frequency, unbalanced, quasi-static time series (15-min steps). The 11 kV bus is a Thevenin
source held at Vsub (ideal OLTC set point). Its impedance is the series combination of the 33 kV
network and one 33/11 kV transformer. Every 11 kV section is a 3-wire ACSR Dog line; impedances
follow from Carson's equations in OpenDSS (LineGeometry). All DTs are Dyn11 with GIS %Z, losses and
magnetising current. The garage DT feeds a 4-wire AAC Wasp line with an explicit, earthed neutral.

Public functions
  Feeder(overrides)               build the circuit
  .set_base(P_mean_kw)            mean real power of the feeder load (allocated to DTs by kVA)
  .run_day(base_pu, ev_kw, ...)   96-step daily run; returns a dict of time series
"""
import csv, math, os, json
import numpy as np
import opendssdirect as dss
import params_v2 as PV

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def read_csv(path):
    with open(path, encoding="utf8") as f:
        return list(csv.DictReader(f))


class Feeder:
    def __init__(self, root=ROOT, **ov):
        self.root = root
        self.p = {k: PV.v(k) for k in PV.PAR}
        self.p.update(ov)
        fd = os.path.join(root, ov.get("feeder_dir", "data/feeder"))
        self.buses = read_csv(os.path.join(fd, "buses.csv"))
        self.lines = read_csv(os.path.join(fd, "lines.csv"))
        self.dts = read_csv(os.path.join(fd, "dts.csv"))
        self.n_ev = ov.get("n_ev", 10)
        self.ev_phase = ov.get("ev_phase", None)       # list of phase numbers 1..3 per vehicle
        self.garage_choice = ov.get("garage_choice", "far")
        self.alloc = ov.get("alloc", "kVA")
        self._build()

    # ------------------------------------------------------------------ build
    def _garage_dt(self):
        """Index into self.dts of the garage DT: the 200 kVA DT with the largest (far), median (mid)
        or smallest (near) electrical distance (sum of line lengths) from the substation."""
        par = {int(l["to"]): (int(l["from"]), float(l["length_m"])) for l in self.lines}

        def dist(b):
            d = 0.0
            while b in par:
                b, L = par[b]; d += L
            return d
        cand = [(dist(int(d["bus"])), i) for i, d in enumerate(self.dts) if float(d["kVA"]) == 200]
        cand.sort()
        if self.p.get("garage_dt_name"):
            k = [j for j, (_, i) in enumerate(cand) if self.dts[i]["name"] == self.p["garage_dt_name"]][0]
        else:
            k = {"near": 0, "mid": len(cand) // 2, "far": len(cand) - 1}[self.garage_choice]
        self.garage_dist_m = cand[k][0]
        self.dist_of_bus = {int(b["bus"]): dist(int(b["bus"])) for b in self.buses}
        return cand[k][1]

    def _build(self):
        p = self.p
        rf = p["route_factor"]
        Tc = p["T_cond"]; a = p["alpha_al"]
        mv = p.get("mv_conductor", "dog")                      # 'dog' (base) or 'wolf' (sensitivity)
        R_dog = p[f"{mv}_R20"] * (1 + a * (Tc - 20)); R_wasp = p["wasp_R20"] * (1 + a * (Tc - 20))
        d_mv = p[f"{mv}_d_mm"]
        V11 = p["V_LL_mv"]; Vlv = p["V_LL_lv"]
        # Thevenin at 11 kV: 33 kV network + one 33/11 kV transformer (per-unit on 100 MVA)
        z_net = 100.0 / p["Ssc33_MVA"]; z_tr = p["Z_sub_pct"] / 100 * 100.0 / p["S_sub_MVA"]
        self.Ssc11_MVA = 100.0 / (z_net + z_tr)
        xr = p["XR_sub"]
        c = ["clear", "set DefaultBaseFrequency=50",
             f"new circuit.jalkuri basekv={V11} pu={p['Vsub_pu']} phases=3 bus1=b0 MVAsc3={self.Ssc11_MVA:.3f} "
             f"MVAsc1={self.Ssc11_MVA:.3f} x1r1={xr} x0r0={xr}",
             f"new wiredata.dog Rdc={R_dog:.5f} Rac={R_dog:.5f} Runits=km diam={d_mv} radunits=mm normamps={p['dog_amp']}",
             f"new wiredata.wasp Rdc={R_wasp:.5f} Rac={R_wasp:.5f} Runits=km diam={p['wasp_d_mm']} radunits=mm normamps=249",
             f"new linegeometry.mv nconds=3 nphases=3 reduce=no units=m",
             ]
        xs = p["mv_spacing_m"]; h = p["mv_height_m"]
        for i in range(3):
            c.append(f"~ cond={i+1} wire=dog x={xs[i]} h={h}")
        s = p["lv_spacing_m"]
        c.append(f"new linegeometry.lv nconds=4 nphases=3 reduce=no units=m")
        for i in range(4):
            c.append(f"~ cond={i+1} wire=wasp x=0 h={7.0 - i*s:.2f}")
        for l in self.lines:
            c.append(f"new line.l{l['to']} bus1=b{l['from']} bus2=b{l['to']} geometry=mv length={float(l['length_m'])*rf/1000:.5f} units=km rho={p['rho_earth']}")
        self.ig = self._garage_dt()
        # ensemble study: random deviation from the kVA allocation, keyed by DT name; phase shares of the other DTs
        am = p.get("alloc_mult") or {}
        mult = [am.get(d["name"], 1.0) for d in self.dts]
        self.dt_unb = p.get("dt_unb")
        kva_tot = sum(float(d["kVA"]) * m for d, m in zip(self.dts, mult))
        cons_tot = sum(float(d["consumers"]) for d in self.dts)
        self.share = []
        for i, d in enumerate(self.dts):
            kva = float(d["kVA"]); Z = float(d["Zpct"]); Rpct = float(d["CuL_W"]) / (kva * 1000) * 100
            X = math.sqrt(Z ** 2 - Rpct ** 2); nll = float(d["NLL_W"]) / (kva * 1000) * 100
            imag = float(d["imag_pct"]) if d["imag_pct"] not in ("", "None") else p["dt_imag_pct"]
            lvbus = "glv.1.2.3.4" if i == self.ig else f"t{i}.1.2.3"
            c.append(f"new transformer.t{i} phases=3 windings=2 buses=[b{d['bus']} {lvbus}] conns=[delta wye] "
                     f"kvs=[{V11} {Vlv}] kvas=[{kva} {kva}] %rs=[{Rpct/2:.4f} {Rpct/2:.4f}] xhl={X:.4f} "
                     f"%noloadloss={nll:.4f} %imag={imag}")
            sh = kva * mult[i] / kva_tot if self.alloc == "kVA" else float(d["consumers"]) / cons_tot
            self.share.append(sh)
            if i != self.ig and self.dt_unb is not None:
                for ph in range(3):
                    c.append(f"new load.ld{i}_{ph+1} bus1=t{i}.{ph+1} phases=1 kv={Vlv/math.sqrt(3):.4f} kw=1 "
                             f"pf={p['pf_load']} model=1 vminpu=0.7 vmaxpu=1.3")
            elif i != self.ig:
                c.append(f"new load.ld{i} bus1=t{i}.1.2.3 phases=3 kv={Vlv} kw=1 pf={p['pf_load']} model=1 vminpu=0.7 vmaxpu=1.3")
        # garage DT secondary: explicit neutral (node 4) earthed through Rg
        c.append(f"new reactor.rgdt phases=1 bus1=glv.4 bus2=glv.0 R={p['Rg_dt']} X=0")
        c.append(f"new line.lvg bus1=glv.1.2.3.4 bus2=gar.1.2.3.4 geometry=lv length={p['lv_len_m']/1000:.4f} units=km rho={p['rho_earth']}")
        c.append(f"new reactor.rggar phases=1 bus1=gar.4 bus2=gar.0 R={p['Rg_garage']} X=0")
        Vph = Vlv / math.sqrt(3)
        for ph in range(3):
            c.append(f"new load.oc{ph+1} bus1=glv.{ph+1}.4 phases=1 kv={Vph:.4f} kw=1 pf={p['pf_load']} model=1 vminpu=0.7 vmaxpu=1.3")
        if self.ev_phase is None:
            self.ev_phase = [k % 3 + 1 for k in range(self.n_ev)]
        for k in range(self.n_ev):
            c.append(f"new load.ev{k} bus1=gar.{self.ev_phase[k]}.4 phases=1 kv={Vph:.4f} kw=0 pf=1 model=1 vminpu=0.7 vmaxpu=1.3")
        c.append(f"set voltagebases=[{V11} {Vlv}]")
        c.append("calcvoltagebases")
        c.append("set mode=snapshot controlmode=off maxiterations=50")
        self.dss_text = c
        dss.Basic.ClearAll()
        for cmd in c:
            dss.Text.Command(cmd)
        dss.Solution.Solve()
        self.mv_bus_names = [f"b{b['bus']}" for b in self.buses]
        self.kva_g = float(self.dts[self.ig]["kVA"])
        self.unb = p["lv_unbalance"]
        self.base_mean_kw = None

    def write_dss(self, path):
        with open(path, "w", encoding="utf8") as f:
            f.write("\n".join(self.dss_text) + "\nsolve\n")

    # ------------------------------------------------------------------ run
    def set_base(self, P_mean_kw):
        self.base_mean_kw = P_mean_kw

    def _set_loads(self, base_pu, garage_other_scale=1.0):
        """base_pu: feeder load / its annual mean (scalar). The garage DT's own customers are scaled
        by garage_other_scale (stress cases with a higher DT preload)."""
        P = self.base_mean_kw * base_pu
        for i, sh in enumerate(self.share):
            if i == self.ig:
                Pg = P * sh * garage_other_scale
                for ph in range(3):
                    dss.Loads.Name(f"oc{ph+1}"); dss.Loads.kW(Pg * self.unb[ph])
            elif self.dt_unb is not None:
                u = self.dt_unb[self.dts[i]["name"]]
                for ph in range(3):
                    dss.Loads.Name(f"ld{i}_{ph+1}"); dss.Loads.kW(P * sh * u[ph])
            else:
                dss.Loads.Name(f"ld{i}"); dss.Loads.kW(P * sh)

    def solve_step(self, base_pu, ev_kw, ev_pf, garage_other_scale=1.0):
        self._set_loads(base_pu, garage_other_scale)
        for k in range(self.n_ev):
            dss.Loads.Name(f"ev{k}"); dss.Loads.kW(float(ev_kw[k])); dss.Loads.PF(float(ev_pf[k]) if ev_kw[k] > 0 else 1.0)
        dss.Solution.Solve()
        if not dss.Solution.Converged():
            raise RuntimeError("OpenDSS did not converge")
        out = {}
        Vmv = []
        for b in self.mv_bus_names:
            dss.Circuit.SetActiveBus(b); Vmv.append(min(dss.Bus.puVmagAngle()[0::2]))
        out["Vmv_min"] = min(Vmv)
        dss.Circuit.SetActiveBus(f"b{self.dts[self.ig]['bus']}"); out["Vmv_gdt"] = min(dss.Bus.puVmagAngle()[0::2])
        dss.Circuit.SetActiveBus("gar"); va = np.array(dss.Bus.VMagAngle()).reshape(-1, 2)
        V = va[:, 0] * np.exp(1j * np.radians(va[:, 1]))          # nodes 1,2,3,4
        Vpn = np.abs(V[:3] - V[3]); out["Vgar_pn"] = Vpn; out["Vgar_n"] = abs(V[3])
        a = np.exp(2j * np.pi / 3)
        Vp = V[:3] - V[3]
        V1 = (Vp[0] + a * Vp[1] + a * a * Vp[2]) / 3; V2 = (Vp[0] + a * a * Vp[1] + a * Vp[2]) / 3
        out["VUF_gar"] = abs(V2) / abs(V1) * 100
        dss.Circuit.SetActiveElement(f"transformer.t{self.ig}")
        I = np.array(dss.CktElement.Currents()).reshape(-1, 2)
        Ic = I[:, 0] + 1j * I[:, 1]
        # winding 1 (delta, 3 conductors + 1 unused) then winding 2 (4 conductors)
        nc = dss.CktElement.NumConductors()
        Isec = Ic[nc:nc + 4]
        out["Idt_ph"] = np.abs(Isec[:3]); out["Idt_n"] = abs(Isec[3])
        S = np.array(dss.CktElement.Powers()).reshape(-1, 2)
        out["Sdt_kva"] = abs(complex(*S[:nc].sum(axis=0)))
        dss.Circuit.SetActiveElement("line.lvg")
        Il = np.array(dss.CktElement.Currents()).reshape(-1, 2); Il = Il[:, 0] + 1j * Il[:, 1]
        out["Ilv_n"] = abs(Il[3])
        out["Plv_loss_kw"] = dss.CktElement.Losses()[0] / 1e3
        L = dss.Circuit.Losses(); out["Ploss_kw"] = L[0] / 1e3; out["Qloss_kvar"] = L[1] / 1e3
        Pt = dss.Circuit.TotalPower(); out["Phead_kw"] = -Pt[0]; out["Qhead_kvar"] = -Pt[1]
        return out

    def run_day(self, base_pu_96, ev_kw, ev_pf, garage_other_scale=1.0):
        """base_pu_96: (96,) ; ev_kw: (n_ev, 96) fundamental real power per charger; ev_pf: (n_ev,) DPF."""
        T = len(base_pu_96)
        keys = None; res = {}
        for t in range(T):
            o = self.solve_step(base_pu_96[t], ev_kw[:, t], ev_pf, garage_other_scale)
            if keys is None:
                keys = list(o)
                for k in keys:
                    res[k] = np.zeros((T,) + np.shape(o[k]))
            for k in keys:
                res[k][t] = o[k]
        return res


if __name__ == "__main__":
    import time
    F = Feeder()
    F.write_dss(os.path.join(ROOT, "data", "feeder", "jalkuri.dss"))
    F.set_base(1700.0)
    t0 = time.time()
    r = F.run_day(np.ones(96), np.full((10, 96), 1.2), np.full(10, 0.87))
    print("96 steps in %.2f s" % (time.time() - t0))
    print("Ssc11 MVA %.1f, garage DT %s at %.0f m" % (F.Ssc11_MVA, F.dts[F.ig]["name"], F.garage_dist_m))
    for k in ["Vmv_min", "Vmv_gdt", "Vgar_n", "VUF_gar", "Idt_n", "Ilv_n", "Sdt_kva", "Ploss_kw", "Phead_kw", "Qhead_kvar", "Plv_loss_kw"]:
        print(k, np.round(r[k][0], 4))
    print("Vgar_pn", r["Vgar_pn"][0], "Idt_ph", r["Idt_ph"][0])
