function V2 = design_chargerA(E, Ptarget, prm)
%DESIGN_CHARGERA  Secondary voltage of a line-frequency-transformer charger.
%   Finds the rms secondary voltage V2 of the 230 V / V2 transformer such that
%   a diode-bridge charger feeding a battery of EMF E (V) through the total
%   loop resistance/inductance delivers an average DC power Ptarget (W).
%   Uses a periodic steady-state ODE of the conduction interval:
%     L di/dt = |sqrt(2) V2 sin(wt)| - 2 Vf - E - R i,  i >= 0.
%   prm fields: f, Sbase, Rpu, Xpu (per winding), Rint, Ldc, Vf, Ron.

w = 2*pi*prm.f;
fun = @(V2) dcpower(V2) - Ptarget;
V2 = fzero(fun, [E/sqrt(2)*1.02, E*1.5]);

    function P = dcpower(V2)
        Zb = V2^2 / prm.Sbase;                       % secondary base impedance
        R = 2*prm.Rpu*Zb + prm.Rint + 2*prm.Ron;     % both windings referred
        L = 2*prm.Xpu*Zb/w + prm.Ldc;
        dt = 1e-6; Tp = 1/prm.f; n = round(10*Tp/dt);
        i = 0; acc = 0; cnt = 0;
        for k = 1:n
            t = k*dt;
            v = abs(sqrt(2)*V2*sin(w*t)) - 2*prm.Vf - E;
            i = i + dt*(v - R*i)/L;
            if i < 0, i = 0; end
            if k > n - round(Tp/dt)            % average over the last cycle
                acc = acc + i; cnt = cnt + 1;
            end
        end
        P = E * acc/cnt + prm.Rint*0;           % power into the battery EMF
    end
end
