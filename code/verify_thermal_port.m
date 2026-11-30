function verify_thermal_port(root)
%VERIFY_THERMAL_PORT  Writes results/v2/thermal_port_check.csv: the MATLAB C57.91/C57.110 model (v1)
%   on a fixed test input. code/verify_thermal_port.py compares the Python port with it.
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
T = 96; t = (0:T-1)';
K = 0.4 + 0.9*exp(-((t - 40)/12).^2);                % test loading (pu)
Tamb = 28 + 4*sin(2*pi*(t - 20)/T);
r = [1; zeros(49,1)]; r(3) = 0.35; r(5) = 0.08; r(7) = 0.04;
[FHL, FHLS] = harmonic_loss_factor(r, (1:50)');
tr = struct('dTO_R', 50, 'dH_R', 15, 'R', 2860/480, 'n', 0.8, 'm', 0.8, 'tauTO_h', 3, 'tauW_h', 4/60, ...
    'PEC_R', 0.10, 'POSL_R', 0.05);
K2 = (K.^2)';
ellTO = K2 .* (1 + FHL*tr.PEC_R + FHLS*tr.POSL_R) / (1 + tr.PEC_R + tr.POSL_R);
ellH  = K2 .* (1 + FHL*tr.PEC_R) / (1 + tr.PEC_R);
[thH, FEQA, thTO] = transformer_thermal(ellTO, ellH, Tamb', 0.25, tr);
writetable(table(t, K, Tamb, thTO', thH', repmat(FEQA, T, 1), repmat(FHL, T, 1), repmat(FHLS, T, 1), ...
    'VariableNames', {'t', 'K', 'Tamb', 'thTO', 'thH', 'FEQA', 'FHL', 'FHLS'}), ...
    fullfile(root, 'results', 'v2', 'thermal_port_check.csv'));
end
