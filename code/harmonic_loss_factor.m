function [FHL, FHLSTR, thdI] = harmonic_loss_factor(Ih_over_I1, h)
%HARMONIC_LOSS_FACTOR  IEEE C57.110-2018 harmonic loss factors.
%   Ih_over_I1 : H x M matrix of harmonic currents normalised to the
%                fundamental (row 1 = 1), one column per time step.
%   h          : H x 1 harmonic orders (1..H)
%   F_HL     = sum (Ih/I1)^2 h^2   / sum (Ih/I1)^2   (winding eddy loss)
%   F_HL-STR = sum (Ih/I1)^2 h^0.8 / sum (Ih/I1)^2   (other stray loss)
r2 = Ih_over_I1.^2;
den = sum(r2, 1);
FHL = sum(r2 .* (h(:).^2), 1) ./ den;
FHLSTR = sum(r2 .* (h(:).^0.8), 1) ./ den;
thdI = sqrt(sum(r2(2:end,:), 1));
end
