function F = sample_fleet(E, N100, rs)
%SAMPLE_FLEET  Draw the 100 %-penetration fleet of one Monte Carlo day.
%   N100 : nbus x 1 vector of vehicles per bus at 100 % penetration.
%   rs   : RandStream (fixed seed per Monte Carlo day).
%   Lower penetrations use the first ceil-rounded subset at every bus
%   (common random numbers across penetration levels and strategies).
nb = numel(N100);
busList = repelem((1:nb)', N100);
rankInBus = zeros(size(busList));
for b = 1:nb
    idx = find(busList == b);
    rankInBus(idx) = (1:numel(idx))';
end
n = numel(busList);
F.n = n;
F.bus = busList;
F.rank = rankInBus;                        % 1..N100(b)
F.Nbus100 = N100(busList);
tn = @(p) trunc_normal(rs, p(1), p(2), p(3), p(4), n);
F.arr = tn(E.arr);                         % h (0..48 scale from midnight of day d)
F.dep = tn(E.dep);
F.V = 48 + 12*(rs.rand(n,1) < E.share60V);
F.Ah = E.Ah_LA(1) + diff(E.Ah_LA)*rs.rand(n,1);
F.DoD = tn(E.DoD);
F.Edrive = F.V .* F.Ah .* F.DoD / 1000;    % kWh drawn from the battery while driving
F.uTech = rs.rand(n,1);                    % Li-ion if uTech < liShare
F.uPdc = rs.rand(n,1);                     % position inside charger-power range
F.uS2 = rs.rand(n,1);                      % reserved (not used by default S2)
% ---- additional vehicles for penetrations above 100 % (hosting-capacity runs).
% Drawn AFTER all draws above from the same stream, so the 0-100 % fleet is
% unchanged (common random numbers with the original study).
maxPen = max(E.pens);
if maxPen > 1
    Nx = round(maxPen * N100) - N100;          % extra vehicles per bus
    X.bus = repelem((1:nb)', Nx);
    X.rank = zeros(size(X.bus));
    for b = 1:nb
        idx = find(X.bus == b);
        X.rank(idx) = N100(b) + (1:numel(idx))';
    end
    m = numel(X.bus);
    X.Nbus100 = N100(X.bus);
    tn = @(p) trunc_normal(rs, p(1), p(2), p(3), p(4), m);
    X.arr = tn(E.arr); X.dep = tn(E.dep);
    X.V = 48 + 12*(rs.rand(m,1) < E.share60V);
    X.Ah = E.Ah_LA(1) + diff(E.Ah_LA)*rs.rand(m,1);
    X.DoD = tn(E.DoD);
    X.Edrive = X.V .* X.Ah .* X.DoD / 1000;
    X.uTech = rs.rand(m,1); X.uPdc = rs.rand(m,1); X.uS2 = rs.rand(m,1);
    for f = {'bus','rank','Nbus100','arr','dep','V','Ah','DoD','Edrive','uTech','uPdc','uS2'}
        F.(f{1}) = [F.(f{1}); X.(f{1})];
    end
    F.n = n + m;
end
end

function x = trunc_normal(rs, mu, sd, lo, hi, n)
x = mu + sd*rs.randn(n,1);
bad = x < lo | x > hi;
while any(bad)
    x(bad) = mu + sd*rs.randn(sum(bad),1);
    bad = x < lo | x > hi;
end
end
