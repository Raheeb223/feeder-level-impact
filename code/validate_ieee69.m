function val = validate_ieee69(root)
%VALIDATE_IEEE69  Base case of the IEEE 69-bus feeder (Baran & Wu, 1989b) with the
%   backward/forward sweep; compared with published base-case values:
%   total real loss 224.95 kW and minimum voltage 0.9092 pu at bus 65
%   (Barnwal et al. 2026, base case without P/PQV buses; also 0.225 MW in
%   Kalajahi et al. 2020). Requirement: error < 1 %.
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
net = ieee69_data();
lf = loadflow_bfs(net, net.P, net.Q, 1.0);
Vm = abs(lf.V);
[vmin, ib] = min(Vm);
quant = {'Total real power loss (kW)'; 'Minimum voltage (pu)'; 'Bus of minimum voltage'; ...
         'Total load P (kW)'; 'Total load Q (kvar)'};
refv = [224.95; 0.9092; 65; 3802.1; 2694.7];
simv = [lf.PlosskW; vmin; ib; sum(net.P); sum(net.Q)];
errp = 100 * abs(simv - refv) ./ refv;
Tval = table(quant, refv, simv, errp, 'VariableNames', {'Quantity', 'Reference', 'This_model', 'Error_percent'});
writetable(Tval, fullfile(root, 'results', 'validation69.csv'));
val.table = Tval;
disp(Tval);
assert(all(errp(1:2) < 1), 'IEEE 69-bus validation failed: error > 1 %');
assert(ib == 65, 'Minimum-voltage bus is not bus 65');
end
