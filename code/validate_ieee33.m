function val = validate_ieee33(root)
%VALIDATE_IEEE33  Reproduce the Baran & Wu (1989) base case and check error < 1 %.
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
net = ieee33_data();
lf = loadflow_bfs(net, net.P, net.Q, 1.0);
Vm = abs(lf.V);
[vmin, ib] = min(Vm);
% Reference values widely reported for the base case of Baran & Wu (1989):
ref.loss = 202.67;   % kW
ref.vmin = 0.9131;   % pu at bus 18
quant = {'Total real power loss (kW)'; 'Minimum voltage (pu)'; 'Bus of minimum voltage'; ...
         'Total load P (kW)'; 'Total load Q (kvar)'};
refv = [ref.loss; ref.vmin; 18; 3715; 2300];
simv = [lf.PlosskW; vmin; ib; sum(net.P); sum(net.Q)];
errp = 100 * abs(simv - refv) ./ refv;
Tval = table(quant, refv, simv, errp, 'VariableNames', ...
    {'Quantity', 'Reference', 'This_model', 'Error_percent'});
writetable(Tval, fullfile(root, 'results', 'validation.csv'));
writematrix([(1:33)' Vm], fullfile(root, 'results', 'validation_voltage_profile.csv'));
val.table = Tval; val.Vm = Vm; val.loss = lf.PlosskW; val.vmin = vmin; val.ibus = ib;
val.Qloss = lf.QlosskVAr;
disp(Tval);
assert(all(errp(1:2) < 1), 'IEEE 33-bus validation failed: error > 1 %');
assert(ib == 18, 'Minimum-voltage bus is not bus 18');
end
