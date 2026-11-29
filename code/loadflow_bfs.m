function out = loadflow_bfs(net, PkW, QkVAr, V0, tol, maxit)
%LOADFLOW_BFS  Backward/forward sweep load flow for a radial feeder.
%   out = loadflow_bfs(net, P, Q) solves T operating points at once.
%   P, Q : nbus x T matrices of constant-power loads (kW, kvar).
%   V0   : substation voltage magnitude (pu), default 1.0.
%   Implementation follows the BIBC/BCBV direct formulation of
%   Teng (2003), doi:10.1109/TPWRD.2003.813818:
%     backward sweep  I_br = BIBC * I_load
%     forward sweep   V    = V0 - BCBV * I_br  (= V0 - DLF * I_load)
%   Outputs (struct): V (nbus x T complex pu), Ibr (nbr x T pu),
%   PlosskW (1 x T), PheadkW / QheadkVAr (1 x T, substation import),
%   iter (iterations used).

if nargin < 4 || isempty(V0), V0 = 1.0; end
if nargin < 5 || isempty(tol), tol = 1e-9; end
if nargin < 6 || isempty(maxit), maxit = 100; end
nb = net.nbus; T = size(PkW, 2);
S = (PkW(2:nb,:) + 1j*QkVAr(2:nb,:)) / net.Sbase_kVA;   % pu
V = V0 * ones(nb-1, T) + 0j;
for it = 1:maxit
    Iload = conj(S ./ V);
    Vnew = V0 - net.DLF * Iload;
    err = max(abs(Vnew(:) - V(:)));
    V = Vnew;
    if err < tol, break; end
end
if err >= tol
    warning('loadflow_bfs:noconv', 'BFS did not converge (err=%g)', err);
end
Iload = conj(S ./ V);
Ibr = net.BIBC * Iload;
out.V = [V0 * ones(1, T); V];
out.Ibr = Ibr;
out.PlosskW = (real(net.z).' * abs(Ibr).^2) * net.Sbase_kVA;
out.QlosskVAr = (imag(net.z).' * abs(Ibr).^2) * net.Sbase_kVA;
out.PheadkW = sum(PkW(2:nb,:), 1) + out.PlosskW;
out.QheadkVAr = sum(QkVAr(2:nb,:), 1) + out.QlosskVAr;
out.iter = it;
end
